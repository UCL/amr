use crate::engine_v3::acquisition::{
    acquisition_diagnostic_checksum_enabled, cross_group_geometric_avx512_available,
    prepared_acquisition_context_enabled, prevention_gate_cell_index, simulation_year,
    AcquisitionBaselineClearanceInput, AcquisitionDecompositionBounds, AcquisitionEnvelopeTable,
    AcquisitionEvent, AcquisitionFullEvaluationInput, AcquisitionGenerationReport,
    AcquisitionNativeTraversalScratch, AcquisitionPersonContext, AcquisitionPopulation,
    AcquisitionProgram, ExpectedHazardReport, PreventionGateCell, PREVENTION_GATE_CUT_STEP,
    PREVENTION_GATE_MAX_CURRENT_DRUGS,
};
use crate::engine_v3::affinity::{current_cpu, numa_node_for_cpu, pin_current_thread, CpuAffinity};
#[cfg(all(feature = "v3-b17-mode-observer", not(test)))]
use crate::engine_v3::b17_mode_observer::B17_MODE_OBSERVER_HORIZON_DAYS;
#[cfg(feature = "v3-b17-mode-observer")]
use crate::engine_v3::b17_mode_observer::{
    classify_b17_marker_eligible_acquisition, s63_marker_lane_positive, B17ModeObserverExchange,
    B17ModeObserverReport, B17ModeWorkerObserver, B17_MODE_OBSERVER_REGION_COUNT,
};
use crate::engine_v3::care::{
    CareAdmissionContext, CarePopulation, CareProgram, HospitalAdmissionEvent,
    HospitalAdmissionGenerationReport,
};
use crate::engine_v3::clinical::{
    ClinicalProgressionProgram, SepsisOnsetContext, SepsisRecoveryContext,
};
use crate::engine_v3::clinical_episode::{
    sepsis_onset_field, ClinicalEpisodeOutputReport, ClinicalEpisodeOutputTracker,
};
use crate::engine_v3::comparison_identity::{
    InitializedStateShardArtifact, InitializedStateShardBuilder, V3BaselineProcessContract,
    V3MatchedBaselineComparisonIdentity, INITIALIZED_PERSON_RECORD_BYTES,
};
use crate::engine_v3::current_state::{self, CurrentStatePersonTracker};
#[cfg(test)]
use crate::engine_v3::daily_summary::{
    DailyAcquisitionBacteriaCount, DailyAcquisitionScalar, DailyClinicalEpisodeCount,
    DailyInfectionContextField,
};
use crate::engine_v3::daily_summary::{
    DailyAcquisitionEvent, DailyActivitySummaryLog, DailyBacteriaCount, DailyCurrentStateField,
    DailyCurrentStateSummaryLog, DailyDeathCause, DailyGenotypeDetailSummaryLayout,
    DailyGenotypeDetailSummaryLog, DailyInfectionContextStock, DailyInfectionContextSummaryLog,
    DailyResistanceSummaryLayout, DailyResistanceSummaryLog, DailyScalar, DailySummaryExchange,
    DailySummaryLayout, DailySummaryLog, DailySyndromeDeathCause, DailyTestingField,
    DailyTestingSummaryLog, WorkerDailySummary, V1_OUTPUT_REGION_COUNT, V1_OUTPUT_SYNDROME_COUNT,
};
use crate::engine_v3::demography::{
    age_at_delta, BirthCalendar, CurrentDemographyInitializationCensus, DemographyProgram,
    GenotypeEpochInitialization,
};
#[cfg(any(test, debug_assertions))]
use crate::engine_v3::genotype::current_v1_resistance_numerator;
use crate::engine_v3::genotype::{
    current_v1_bounded_resistance, CanonicalMicrobiomeGenotypeTable, GenotypeProfileId,
    InfectionProfileContext, InfectionSnapshot, MechanismCountDelta, ResistanceCompartment,
    ResistanceContextDelta, ResistanceGenotypeSummary, ResistanceGenotypeTable,
};
use crate::engine_v3::hgt_donor_index::{HgtDonorIndex, HgtDonorOrdinalFilter};
use crate::engine_v3::lifecycle::{
    AgeTransitionScheduler, ImmunodeficiencyProgressReport, ImmunodeficiencyScheduler,
    LifecycleProgram, TravelPopulation, TravelProgressReport, IMMUNODEFICIENCY_CHRONIC,
    IMMUNODEFICIENCY_NONE, IMMUNODEFICIENCY_TEMPORARY,
};
#[cfg(feature = "v3-versioned-pair-events")]
use crate::engine_v3::microbiome_lifecycle::microbiome_due_version;
use crate::engine_v3::microbiome_lifecycle::{
    microbiome_due_pair, microbiome_pair, split_microbiome_pair, MicrobiomeClearanceProgram,
    MicrobiomeDueEvent, MicrobiomeEventWheel, MICROBIOME_EVENT_UNSCHEDULED,
};
use crate::engine_v3::microbiome_store::{
    acquisition_day_from_timestep, DenseMicrobiomeStore, MISSING_MICROBIOME_ACQUISITION_DAY,
};
use crate::engine_v3::mortality::{
    AcuteMortalityAccumulator, BackgroundMortalityContext, MortalityPopulation, MortalityProgram,
    SeriousIllness, ToxicityMortalityIndex,
};
use crate::engine_v3::person_infection::{PersonInfectionIndex, NO_PERSON_INFECTION_LINK};
use crate::engine_v3::post_infection::{
    normalized_post_infection_evaluation_days, validate_infection_start_day,
    PostInfectionEvaluationStore,
};
use crate::engine_v3::regional_resistance_output::{
    RegionalResistanceFragment, RegionalResistanceOutputAttestation, RegionalResistanceOutputStream,
};
use crate::engine_v3::resistance::{
    site_pressure_drug_mask, ResistanceDynamicsProgram, ResistanceExposure,
};
use crate::engine_v3::rng::{splitmix64, CounterRngKey};
use crate::engine_v3::science::V3ScientificProgram;
use crate::engine_v3::scoped_death_output::{
    cell_index as scoped_death_cell_index, ScopedDeathOutputAttestation, ScopedDeathOutputIdentity,
    ScopedDeathOutputStream, SCOPED_DEATH_AGE_NAMES, SCOPED_DEATH_CAUSE_NAMES,
    SCOPED_DEATH_CELL_COUNT, SCOPED_DEATH_REGION_NAMES,
};
use crate::engine_v3::testing::{TestingContext, TestingProgram};
#[cfg(feature = "r8-23-eligibility-telemetry")]
use crate::engine_v3::treatment::record_uti_course_action;
#[cfg(feature = "r8-05-formulary-telemetry")]
use crate::engine_v3::treatment::{
    record_formulary_course_action, record_formulary_forced_action_suppressed,
    record_formulary_no_viable_candidate, record_formulary_selection_reached,
};
#[cfg(feature = "prophylaxis-pool-telemetry")]
use crate::engine_v3::treatment::{
    record_prophylaxis_course_action, record_prophylaxis_stock, treatment_context_code,
};
use crate::engine_v3::treatment::{
    treatment_availability_region, ActiveSyndromeAccumulator, ActiveSyndromeSet,
    TreatmentActivityExposure, TreatmentExposure, TreatmentExposureStore,
    TreatmentInitiationContext, TreatmentInitiationIndex, TreatmentProgram,
    TreatmentSelectionContext, TreatmentSelectionTrigger, TreatmentStartOutcome,
    TreatmentUseContext,
};
use crate::engine_v3::{FaultSignal, WorkerExitGuard};
use crate::engine_v3::{ProfileObservation, ProfileReservoirExchange, SyndromeAcquisitionProgram};
use crate::simulation::population::{Region, BACTERIA_LIST, INFECTION_EPS};
use std::cell::UnsafeCell;
use std::collections::BTreeMap;
use std::fs::File;
use std::io::Write;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

const GENOTYPE_SYNTHETIC_STATE_SEED: u64 = 0x4D52_5341_564D_5233;
const SYNTHETIC_OUTPUT_REGION_DOMAIN: u64 = 0xA9ED_8B4F_0380_0001;
const BIRTH_VACCINATION_STREAM: u64 = 0x5641_4343_494E_4154;
const BIRTH_VACCINATION_WITNESS_DOMAIN: u64 = 0xB17B_5ACC_1A7E_DA7A;
const INFECTION_CLINICAL_SYMPTOMATIC: u8 = 1 << 0;
const INFECTION_CLINICAL_SEPSIS: u8 = 1 << 1;
type TreatmentTrackingReport = (u64, u64, u64, u64, u64, u64, u64);
type TreatmentInitiationReport = (u64, u64, u64, u64, u64);
type TreatmentToxicityReport = (u64, u64, u64, u64);
const INFECTION_CLINICAL_SEVERE_SYMPTOMATIC: u8 = 1 << 2;
const INFECTION_SERIOUS_RESISTANCE: u8 = 1 << 3;
const INFECTION_RESISTANCE_RESULT_READY: u8 = 1 << 4;
const INFECTION_HOSPITAL_ACQUIRED: u8 = 1 << 5;
const INFECTION_ANY_RESISTANCE: u8 = 1 << 6;
const INFECTION_CARRIER: u8 = 1 << 7;
const NO_DIAGNOSTIC_SLOT: u32 = u32::MAX;
const NO_DIAGNOSTIC_DAY: u32 = u32::MAX;
const NO_TRACKING_POSITION: u32 = u32::MAX;
const DEATH_CAUSE_NONE: u8 = 0;
const DEATH_CAUSE_BACKGROUND: u8 = 1;
const DEATH_CAUSE_SEPSIS: u8 = 2;
const DEATH_CAUSE_INFECTION_NON_SEPSIS: u8 = 3;
const DEATH_CAUSE_DRUG_TOXICITY: u8 = 4;
// Current-v1 `ed0243b4` casts `(5.0 * 365.25)` and `(65.0 * 365.25)`
// to i32 before S05/S06 attribution (simulation.rs:5197-5207).
const DEATH_UNDER_5_BOUNDARY_DAYS: u32 = 1_826;
const DEATH_OVER_65_BOUNDARY_DAYS: u32 = 23_741;
#[cfg(not(feature = "v3-versioned-pair-events"))]
const MICROBIOME_REVERSION_UNSCHEDULED: u32 = u32::MAX;
const MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED: u32 = u32::MAX;
const MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM: u64 = 0xA409_3822_299F_31D0;
const MICROBIOME_RESISTANCE_GENERATION_MASK: u32 = (1 << 31) - 1;
const MICROBIOME_RESISTANCE_HOSPITAL_BIT: u32 = 1 << 31;

/// A worker numbers its person and organism pairs with `u32`, and `u32::MAX` marks a
/// missing entry. This bounds one worker's share, not the population. More workers
/// hold more people.
pub(crate) const MAX_PEOPLE_PER_WORKER: usize = u32::MAX as usize / BACTERIA_LIST.len();

/// Check one worker's organism table by arithmetic, before anything is allocated.
/// Every pair needs a `u32` ID, and the table's size in bytes must be addressable.
/// This does not measure memory, so a run that passes can still run out.
pub(crate) fn check_worker_storage(people: usize) -> Result<(), String> {
    if people > MAX_PEOPLE_PER_WORKER {
        return Err(format!(
            "{people} people are too many for one worker, which can index at most \
             {MAX_PEOPLE_PER_WORKER}. Use more workers."
        ));
    }
    if DenseMicrobiomeStore::checked_pair_count(people, BACTERIA_LIST.len()).is_none() {
        return Err(format!(
            "the organism table for one worker's {people} people is too large for this \
             build to address"
        ));
    }
    Ok(())
}

/// V1 counts per-bacterium death multiplicity for the three known
/// non-background causes only. Unknown/none values fail closed exactly like
/// the v1 `count_in_deaths_by_bacteria = false` default.
#[inline]
fn death_cause_counts_by_bacteria(cause: u8) -> bool {
    matches!(
        cause,
        DEATH_CAUSE_SEPSIS | DEATH_CAUSE_INFECTION_NON_SEPSIS | DEATH_CAUSE_DRUG_TOXICITY
    )
}

/// Exact current-v1 regional death-column cause order. Unknown and absent
/// causes fail closed to background in the v1 accounting block.
#[inline]
fn contextual_death_cause(cause: u8) -> DailyDeathCause {
    match cause {
        DEATH_CAUSE_SEPSIS => DailyDeathCause::Sepsis,
        DEATH_CAUSE_INFECTION_NON_SEPSIS => DailyDeathCause::InfectionNonSepsis,
        DEATH_CAUSE_DRUG_TOXICITY => DailyDeathCause::DrugToxicity,
        DEATH_CAUSE_NONE | DEATH_CAUSE_BACKGROUND => DailyDeathCause::Background,
        _ => DailyDeathCause::Background,
    }
}

/// Record-level S93/S94 predicate. V1's sepsis plane follows septic state
/// without an EPS gate; its non-sepsis plane requires strict above-EPS and
/// non-septic state. Both accept only syndrome IDs 1 through 10 and preserve
/// per-record multiplicity.
#[inline]
fn contextual_death_syndrome_cause(
    cause: u8,
    level: f64,
    septic: bool,
    syndrome_id: usize,
) -> Option<DailySyndromeDeathCause> {
    if !(1..=V1_OUTPUT_SYNDROME_COUNT).contains(&syndrome_id) {
        return None;
    }
    match cause {
        DEATH_CAUSE_SEPSIS if septic => Some(DailySyndromeDeathCause::Sepsis),
        DEATH_CAUSE_INFECTION_NON_SEPSIS if level > INFECTION_EPS && !septic => {
            Some(DailySyndromeDeathCause::InfectionNonSepsis)
        }
        _ => None,
    }
}

/// Exact current-v1 S05/S06 integer-age partition. Ages from five through
/// immediately before 65 belong to neither output.
#[inline]
fn death_age_split_field(age_days: u32) -> Option<DailyBacteriaCount> {
    if age_days < DEATH_UNDER_5_BOUNDARY_DAYS {
        Some(DailyBacteriaCount::DeathsUnder5)
    } else if age_days >= DEATH_OVER_65_BOUNDARY_DAYS {
        Some(DailyBacteriaCount::DeathsOver65)
    } else {
        None
    }
}

/// Record-level current-v1 S98 contributor predicate. The caller OR-reduces
/// this over one person's pre-retirement records, so every selected death is
/// emitted at most once regardless of qualifying-record multiplicity.
#[inline]
fn death_model_scope_record_qualifies(
    cause: u8,
    level: f64,
    septic: bool,
    included_in_model_scope: bool,
    infection_non_sepsis_minimum_level: f64,
) -> bool {
    // `INFECTION_CLINICAL_SEPSIS` is v3's authoritative per-record sepsis
    // state: production onset/recovery set/clear it, and the mortality
    // observation uses the same bit to select septic versus non-septic
    // exposure. It is therefore the direct v3 counterpart of v1's
    // `individual.sepsis[bacteria]` at this death boundary.
    if !included_in_model_scope {
        return false;
    }
    match cause {
        DEATH_CAUSE_SEPSIS => septic && level > INFECTION_EPS,
        DEATH_CAUSE_INFECTION_NON_SEPSIS => !septic && level > infection_non_sepsis_minimum_level,
        _ => false,
    }
}

/// Use the current region for output. `Home` resolves to the living region, which
/// `CurrentDemography` always supplies. Only `SyntheticStress` can produce `Home/Home`.
/// Assign that fixture a stable region from the global person index so the six-region
/// totals include everyone without depending on worker partitioning, drawing random
/// numbers or storing a dense cache. This fallback cannot establish agreement with v1.
fn resolved_v1_output_region(current: u8, living: u8, global_person: usize) -> u8 {
    if usize::from(current) < V1_OUTPUT_REGION_COUNT {
        return current;
    }
    assert_eq!(
        current,
        Region::Home as u8,
        "v3 current output region {current} is neither canonical nor Home"
    );
    if usize::from(living) < V1_OUTPUT_REGION_COUNT {
        return living;
    }
    assert_eq!(
        living,
        Region::Home as u8,
        "v3 Home output region cannot resolve invalid living region {living}"
    );
    (splitmix64(global_person as u64 ^ SYNTHETIC_OUTPUT_REGION_DOMAIN)
        % V1_OUTPUT_REGION_COUNT as u64) as u8
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct BirthVaccinationReport {
    events: u64,
    witness_sum: u64,
    witness_xor: u64,
}

#[derive(Debug, Clone)]
pub struct GenotypeEpochRuntimeConfig {
    pub people: usize,
    pub worker_count: usize,
    pub initialization: GenotypeEpochInitialization,
    pub carriage_stride: usize,
    pub infection_stride: usize,
    pub mechanism_event_stride: usize,
    pub treatment_infection_stride: usize,
    pub active_drugs_per_treatment: usize,
    pub immune_clearance: bool,
    pub steady_state_clearance_replacement: bool,
    pub acquisition_events: bool,
    pub microbiome_clearance: bool,
    pub clinical_progression: bool,
    pub testing: bool,
    pub hospitalization: bool,
    pub acquisition_disruption_tier_width: f64,
    pub acquisition_disruption_tier_count: usize,
    pub profile_reclaim_stride: usize,
    pub native_summary_reduce: bool,
    pub pin_workers: bool,
    pub worker_cpu_ids: Option<Vec<usize>>,
    pub worker_population_weights: Option<Vec<u32>>,
}

impl GenotypeEpochRuntimeConfig {
    fn normalize(&mut self) {
        self.worker_count = self.worker_count.max(1).min(self.people.max(1));
        self.carriage_stride = self.carriage_stride.max(1);
        self.infection_stride = self.infection_stride.max(1);
        self.mechanism_event_stride = self.mechanism_event_stride.max(1);
        self.treatment_infection_stride = self.treatment_infection_stride.max(1);
        self.active_drugs_per_treatment = self.active_drugs_per_treatment.max(1);
        if !self.acquisition_disruption_tier_width.is_finite()
            || self.acquisition_disruption_tier_width <= 0.0
        {
            self.acquisition_disruption_tier_width = 0.5;
        }
        self.acquisition_disruption_tier_count =
            self.acquisition_disruption_tier_count.max(2).min(256);
        if let Some(worker_cpu_ids) = &self.worker_cpu_ids {
            assert_eq!(
                worker_cpu_ids.len(),
                self.worker_count,
                "v3 worker CPU list must match worker count"
            );
            let mut unique_cpu_ids = worker_cpu_ids.clone();
            unique_cpu_ids.sort_unstable();
            unique_cpu_ids.dedup();
            assert_eq!(
                unique_cpu_ids.len(),
                worker_cpu_ids.len(),
                "v3 worker CPU list must not contain duplicates"
            );
        }
        if let Some(weights) = &self.worker_population_weights {
            assert_eq!(
                weights.len(),
                self.worker_count,
                "v3 worker population weights must match worker count"
            );
            assert!(
                weights.iter().all(|&weight| weight != 0),
                "v3 worker population weights must be positive"
            );
        }
    }
}

/// Build the matched-baseline runtime with fresh `CurrentDemography` initialization.
/// [`GenotypeEpochRunConfig`] selects the epoch and horizon independently of these
/// settings. Set `epoch_start = 0` to simulate from day zero. A later start uses fresh
/// state without simulating the earlier days.
pub fn matched_baseline_runtime_config(
    people: usize,
    worker_count: usize,
    seed: u64,
) -> GenotypeEpochRuntimeConfig {
    GenotypeEpochRuntimeConfig {
        people,
        worker_count,
        initialization: GenotypeEpochInitialization::CurrentDemography { seed },
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 1,
        immune_clearance: true,
        steady_state_clearance_replacement: false,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 0,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    }
}

fn runtime_post_infection_horizon_days<I>(schedule_routes_enabled: bool, evaluation_days: I) -> u32
where
    I: IntoIterator<Item = i32>,
{
    if schedule_routes_enabled {
        evaluation_days
            .into_iter()
            .map(normalized_post_infection_evaluation_days)
            .max()
            .expect("v3 runtime requires at least one treatment bundle")
    } else {
        0
    }
}

pub(crate) fn matched_baseline_post_infection_horizon_days(
    config: &GenotypeEpochRuntimeConfig,
    inputs: &crate::config::MatchedBaselineInputs,
) -> u32 {
    runtime_post_infection_horizon_days(
        config.acquisition_events || config.steady_state_clearance_replacement,
        [TreatmentProgram::from_store(inputs).drug_evaluation_days()],
    )
}

#[derive(Debug, Clone, Copy)]
pub struct GenotypeEpochRunConfig {
    pub passes: usize,
    pub epoch_start: u64,
    pub seed: u64,
    pub calibration_collect_stride: usize,
    pub clearance_prefetch_distance: usize,
}

#[cfg(test)]
#[derive(Debug, Clone, serde::Serialize)]
pub struct Schema6DenominatorWitness {
    pub time_step: u64,
    pub living_start: u64,
    pub owned_by_bacteria: Vec<u64>,
    pub carriers_start_by_bacteria: Vec<u64>,
    pub owned_carriers_by_bacteria: Vec<u64>,
}

#[derive(Debug, Clone)]
pub struct GenotypeEpochWorkerReport {
    pub(crate) journeys: Option<Box<journeys::Sampler>>,
    /// Per-run general episode outcomes by primary syndrome (indices 1 to 10).
    /// The unresolved stock is measured at the end of the run.
    pub course_by_syndrome: Vec<CourseSummary>,
    pub(crate) sti_summary: Box<sti::Summary>,
    pub(crate) bone_summary: Box<bone::Summary>,
    pub(crate) cdi_summary: Box<cdi::Summary>,
    pub(crate) bloodstream_summary: Box<bloodstream::Summary>,
    pub(crate) pathway_summary: pathways::Summary,
    #[cfg(test)]
    pub(crate) schema6_output_oracle: Option<Schema6OutputOracle>,
    #[cfg(test)]
    pub schema6_model_state_sha256: String,
    #[cfg(test)]
    pub schema6_denominator_witness: Vec<Schema6DenominatorWitness>,
    #[cfg(test)]
    pub sepsis_fading_crossings: Vec<(u64, usize, usize, f64, f64)>,
    #[cfg(test)]
    pub sepsis_testing_observations: Vec<(u64, usize, usize, bool, bool, f64)>,
    pub worker_id: usize,
    pub completed_passes: usize,
    pub affinity: CpuAffinity,
    pub people: usize,
    pub carriage_records: usize,
    pub infection_records: usize,
    pub treatment_records: usize,
    pub(crate) clinical_episode_output: ClinicalEpisodeOutputReport,
    pub treatment_cessation_evaluations: u64,
    pub treatment_stops: u64,
    pub treatment_initiation_strata: u64,
    pub treatment_initiation_eligible_people: u64,
    pub treatment_initiation_candidates: u64,
    pub treatment_starts: u64,
    pub treatment_toxicity_inputs: u64,
    pub treatment_toxicity_evaluations: u64,
    pub treatment_toxicity_stops: u64,
    pub treatment_tracking_updates: u64,
    pub treatment_failure_assessments: u64,
    pub treatment_failures: u64,
    pub treatment_failure_switches: u64,
    pub treatment_no_second_line: u64,
    pub treatment_restarts: u64,
    pub post_infection_evaluations: u64,
    pub post_infection_drug_used: u64,
    pub mortality_acute_people: u64,
    pub mortality_toxicity_groups: u64,
    pub mortality_toxicity_candidates: u64,
    pub mortality_background_groups: u64,
    pub mortality_background_envelope_candidates: u64,
    pub mortality_age_transitions: u64,
    pub host_age_transitions: u64,
    pub births: u64,
    pub birth_vaccinations: u64,
    pub birth_vaccination_witness_sum: u64,
    pub birth_vaccination_witness_xor: u64,
    pub vaccinated_people_by_bacteria: Vec<u64>,
    pub deaths_total: u64,
    pub deaths_background: u64,
    pub deaths_sepsis: u64,
    pub deaths_infection_non_sepsis: u64,
    pub deaths_drug_toxicity: u64,
    pub immunodeficiency_transitions: u64,
    pub immunodeficiency_onsets: u64,
    pub immunodeficiency_recoveries: u64,
    pub travel_groups: u64,
    pub travel_departure_candidates: u64,
    pub travel_departures: u64,
    pub travel_returns: u64,
    pub mechanism_events: u64,
    /// Count the distinct candidates evaluated on each path, including those rejected by
    /// the exact phase-start donor predicate. The checksum covers this work stream. A
    /// selector that visits a superset can change the candidate identities, evaluation
    /// count and trajectory for a fixed seed.
    pub hgt_mechanism_evaluations: u64,
    pub hgt_transfers: u64,
    /// Candidates rejected by the exact pre-phase donor predicate after
    /// sampling (see `hgt_mechanism_evaluations`).
    pub hgt_donor_predicate_rejections: u64,
    pub activity_pairs: u64,
    pub activity_deferred_records: u64,
    pub infection_updates: u64,
    pub clearance_candidates: u64,
    pub immune_clearance_events: u64,
    /// EQ-01 P3 G2: infection-days on which the MDR-TB multidrug bonus was
    /// added to the drug effect.
    pub mdr_tb_multidrug_bonus_applications: u64,
    /// EQ-01 P3 G1: infection resolutions classified as drug-assisted.
    pub drug_assisted_infection_clearances: u64,
    /// EQ-01 P3 G1: carriage-clearance draws taken at drug-assisted
    /// resolutions of carriers' infections.
    pub drug_assisted_carriage_clearance_draws: u64,
    /// EQ-01 P3 G1: carriage records cleared by those draws (each is also a
    /// `microbiome_clearance_events` event).
    pub drug_assisted_carriage_clearances: u64,
    pub microbiome_acquisition_groups_visited: u64,
    pub microbiome_acquisition_candidates: u64,
    pub microbiome_acquisition_eligible_candidates: u64,
    pub microbiome_acquisition_base_candidates: u64,
    pub microbiome_acquisition_correction_candidates: u64,
    pub microbiome_acquisition_exact_probability_evaluations: u64,
    pub microbiome_acquisition_events: u64,
    pub microbiome_acquisition_treated_events: u64,
    pub microbiome_treated_baseline_clearances: u64,
    pub microbiome_same_day_clearances: u64,
    pub microbiome_same_day_treated_clearances: u64,
    pub infection_acquisition_candidates: u64,
    pub infection_acquisition_eligible_candidates: u64,
    pub infection_acquisition_events: u64,
    pub infection_prevented_events: u64,
    pub(crate) acquisition_expected_hazard: Option<ExpectedHazardReport>,
    pub local_persistence_incorporations_infection: u64,
    pub local_persistence_incorporations_carriage: u64,
    pub local_persistence_sample_hits_infection: u64,
    pub local_persistence_sample_hits_carriage: u64,
    pub acquisition_native_full_evaluation_applies: u64,
    pub microbiome_clearance_events: u64,
    pub microbiome_clearance_due_entries: u64,
    pub microbiome_clearance_absent_entries: u64,
    pub microbiome_clearance_superseded_entries: u64,
    pub symptom_onset_evaluations: u64,
    pub symptom_onsets: u64,
    pub sepsis_onset_evaluations: u64,
    pub sepsis_onsets: u64,
    pub sepsis_recovery_evaluations: u64,
    pub sepsis_recoveries: u64,
    pub bacterial_test_evaluations: u64,
    pub bacterial_identifications: u64,
    pub resistance_test_evaluations: u64,
    pub resistance_tests_initiated: u64,
    pub resistance_result_evaluations: u64,
    pub resistance_results: u64,
    pub diagnostic_records: usize,
    #[cfg(any(test, debug_assertions))]
    pub testing_identified_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub testing_resistance_records_by_bacteria: Vec<u64>,
    /// Begin-of-day testing counters, refreshed at the pre-rule freeze: the
    /// persisted S26 row for the final epoch equals these sums, while the
    /// live counters above include that day's own rule mutations.
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_testing_identified_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_testing_resistance_tested_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_diagnostic_records: usize,
    #[cfg(any(test, debug_assertions))]
    pub context_active_above_eps_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_carrier_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_currently_hospitalized_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_resistant_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_resistant_carrier_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_resistant_currently_hospitalized_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_hospital_acquired_sum_q_by_pair: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_hospitalized_positive_by_pair: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub context_hospitalized_sum_q_by_pair: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_mic_sum_by_pair: Vec<f64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_mic_lt2_by_pair: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_mechanism_counts: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_microbiome_resistant_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_microbiome_minority_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub genotype_detail_microbiome_majority_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_infection_summary: ResistanceGenotypeSummary,
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_microbiome_summary: ResistanceGenotypeSummary,
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_mechanism_counts: Vec<u64>,
    /// Tests independently recompute the S58/S60/S69/B13/B10/S81/S83 stocks from the
    /// final slabs using v1 formulas and compare them with the typed log.
    #[cfg(test)]
    pub(crate) current_state_stocks: DebugCurrentStateStocks,
    pub serious_resistance_records: usize,
    pub serious_resistance_people: usize,
    pub symptomatic_infection_records: usize,
    pub sepsis_infection_records: usize,
    pub symptomatic_people: usize,
    pub sepsis_people: usize,
    pub alive_people: usize,
    pub unborn_people: usize,
    pub hospital_admission_groups: u64,
    pub hospital_admission_candidates: u64,
    pub hospital_admissions: u64,
    pub hospital_discharges: u64,
    pub hospitalized_people: usize,
    /// Completed per-epoch participations in the profile-reservoir feedback
    /// exchange. Every worker must report the same count; the run report
    /// retains that common logical-round count rather than summing workers.
    pub profile_feedback_evaluations: u64,
    pub profile_reservoir_profiles: usize,
    pub unique_profiles: usize,
    pub active_profiles: usize,
    pub profile_bytes: usize,
    pub profiles_reclaimed: u64,
    pub calibration_collect_count: u64,
    pub calibration_profile_cells: u64,
    pub mechanism_elapsed: Duration,
    pub hgt_elapsed: Duration,
    pub activity_elapsed: Duration,
    pub progression_elapsed: Duration,
    pub clinical_elapsed: Duration,
    pub treatment_elapsed: Duration,
    pub mortality_elapsed: Duration,
    pub host_age_transition_elapsed: Duration,
    pub birth_elapsed: Duration,
    pub immunodeficiency_elapsed: Duration,
    pub travel_elapsed: Duration,
    pub hospitalization_elapsed: Duration,
    pub acquisition_elapsed: Duration,
    pub acquisition_infection_generation_elapsed: Duration,
    pub acquisition_microbiome_generation_elapsed: Duration,
    pub acquisition_microbiome_evaluation_elapsed: Duration,
    pub acquisition_genotype_activation_elapsed: Duration,
    pub acquisition_pair_commit_elapsed: Duration,
    pub acquisition_infection_application_elapsed: Duration,
    pub profile_exchange_elapsed: Duration,
    pub publish_barrier_elapsed: Duration,
    pub commit_barrier_elapsed: Duration,
    pub exchange_barrier_elapsed: Duration,
    pub calibration_elapsed: Duration,
    pub elapsed: Duration,
    pub checksum: u64,
}

/// Recompute current stocks from the final slabs using v1 `ed0243b4`. S58 counts people
/// per drug after the rules run, S60 counts current course memberships per bacterium and
/// drug, and S69 counts infected people on any drug per bacterium. B13 counts distinct
/// treated people with a reportable infection. B10 counts distinct living people with any
/// above-epsilon infection showing stored-u16 resistance. S81 and S83 track
/// person-syndrome and bacterium-syndrome counts after the rules run. Tests compare both
/// the incremental exchange stocks and the committed typed rows against this independent
/// scan.
#[cfg(test)]
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct DebugCurrentStateStocks {
    /// Independent B08 scan: distinct living people with at least one
    /// above-EPS infection in the clinical reporting scope.
    pub(crate) clinically_infected_people: u64,
    pub(crate) on_drug_by_drug: Vec<u64>,
    pub(crate) infected_on_drug_by_pair: Vec<u64>,
    pub(crate) infected_on_any_drug_by_bacteria: Vec<u64>,
    pub(crate) infected_and_on_drug_people: u64,
    pub(crate) with_resistance_people: u64,
    pub(crate) infected_people_by_syndrome: Vec<u64>,
    pub(crate) infections_by_bacteria_syndrome: Vec<u64>,
    pub(crate) on_drug_by_region_drug: Vec<u64>,
    pub(crate) living_by_region_age: Vec<u64>,
    pub(crate) hospitalized_by_region: Vec<u64>,
}

#[cfg(test)]
#[derive(Debug, Clone)]
pub(crate) struct Schema6OutputOracle {
    pub(crate) current_state: DebugCurrentStateStocks,
    pub(crate) infection: ResistanceGenotypeSummary,
    pub(crate) microbiome_start: ResistanceGenotypeSummary,
    pub(crate) microbiome_resistant_post: Vec<u64>,
    pub(crate) context: Vec<Vec<u64>>,
    pub(crate) mechanisms: Vec<u64>,
    pub(crate) identified: Vec<u64>,
    pub(crate) resistance_ready: Vec<u64>,
}

#[derive(Debug, Clone)]
pub struct GenotypeEpochRunReport {
    pub people: usize,
    pub worker_count: usize,
    pub completed_passes: usize,
    pub carriage_records: usize,
    pub infection_records: usize,
    pub treatment_records: usize,
    pub treatment_cessation_evaluations: u64,
    pub treatment_stops: u64,
    pub treatment_initiation_strata: u64,
    pub treatment_initiation_eligible_people: u64,
    pub treatment_initiation_candidates: u64,
    pub treatment_starts: u64,
    pub treatment_toxicity_inputs: u64,
    pub treatment_toxicity_evaluations: u64,
    pub treatment_toxicity_stops: u64,
    pub treatment_tracking_updates: u64,
    pub treatment_failure_assessments: u64,
    pub treatment_failures: u64,
    pub treatment_failure_switches: u64,
    pub treatment_no_second_line: u64,
    pub treatment_restarts: u64,
    pub post_infection_evaluations: u64,
    pub post_infection_drug_used: u64,
    pub mortality_acute_people: u64,
    pub mortality_toxicity_groups: u64,
    pub mortality_toxicity_candidates: u64,
    pub mortality_background_groups: u64,
    pub mortality_background_envelope_candidates: u64,
    pub mortality_age_transitions: u64,
    pub host_age_transitions: u64,
    pub births: u64,
    pub birth_vaccinations: u64,
    pub birth_vaccination_witness_sum: u64,
    pub birth_vaccination_witness_xor: u64,
    pub vaccinated_people_by_bacteria: Vec<u64>,
    pub deaths_total: u64,
    pub deaths_background: u64,
    pub deaths_sepsis: u64,
    pub deaths_infection_non_sepsis: u64,
    pub deaths_drug_toxicity: u64,
    pub immunodeficiency_transitions: u64,
    pub immunodeficiency_onsets: u64,
    pub immunodeficiency_recoveries: u64,
    pub travel_groups: u64,
    pub travel_departure_candidates: u64,
    pub travel_departures: u64,
    pub travel_returns: u64,
    pub mechanism_events: u64,
    /// Sampled candidate work (see the worker-report contract note).
    pub hgt_mechanism_evaluations: u64,
    pub hgt_transfers: u64,
    /// Candidates rejected by the exact pre-phase donor predicate after
    /// sampling, aggregated over workers.
    pub hgt_donor_predicate_rejections: u64,
    pub activity_pairs: u64,
    pub infection_updates: u64,
    pub clearance_candidates: u64,
    pub immune_clearance_events: u64,
    /// EQ-01 P3 G2: infection-days on which the MDR-TB multidrug bonus was
    /// added to the drug effect, summed over workers.
    pub mdr_tb_multidrug_bonus_applications: u64,
    /// EQ-01 P3 G1: drug-assisted infection resolutions, summed over workers.
    pub drug_assisted_infection_clearances: u64,
    /// EQ-01 P3 G1: carriage-clearance draws at drug-assisted resolutions.
    pub drug_assisted_carriage_clearance_draws: u64,
    /// EQ-01 P3 G1: carriage records cleared by those draws (each is also a
    /// `microbiome_clearance_events` event).
    pub drug_assisted_carriage_clearances: u64,
    pub microbiome_acquisition_candidates: u64,
    pub microbiome_acquisition_eligible_candidates: u64,
    pub microbiome_acquisition_events: u64,
    pub microbiome_acquisition_treated_events: u64,
    pub microbiome_same_day_clearances: u64,
    pub microbiome_same_day_treated_clearances: u64,
    pub infection_acquisition_candidates: u64,
    pub infection_acquisition_eligible_candidates: u64,
    pub infection_acquisition_events: u64,
    pub infection_prevented_events: u64,
    pub(crate) acquisition_expected_hazard: Option<ExpectedHazardReport>,
    pub local_persistence_incorporations_infection: u64,
    pub local_persistence_incorporations_carriage: u64,
    pub local_persistence_sample_hits_infection: u64,
    pub local_persistence_sample_hits_carriage: u64,
    pub acquisition_native_full_evaluation_applies: u64,
    pub microbiome_clearance_events: u64,
    pub symptom_onset_evaluations: u64,
    pub symptom_onsets: u64,
    pub sepsis_onset_evaluations: u64,
    pub sepsis_onsets: u64,
    pub sepsis_recovery_evaluations: u64,
    pub sepsis_recoveries: u64,
    pub bacterial_test_evaluations: u64,
    pub bacterial_identifications: u64,
    pub resistance_test_evaluations: u64,
    pub resistance_tests_initiated: u64,
    pub resistance_result_evaluations: u64,
    pub resistance_results: u64,
    pub diagnostic_records: usize,
    /// Active diagnostic records summed across workers at the final
    /// begin-of-day pre-rule boundary; matches the final persisted S26
    /// identified stock, unlike the post-rule live `diagnostic_records`.
    #[cfg(any(test, debug_assertions))]
    pub pre_rule_diagnostic_records: usize,
    pub serious_resistance_records: usize,
    pub serious_resistance_people: usize,
    pub symptomatic_infection_records: usize,
    pub sepsis_infection_records: usize,
    pub symptomatic_people: usize,
    pub sepsis_people: usize,
    pub alive_people: usize,
    pub unborn_people: usize,
    pub hospital_admission_groups: u64,
    pub hospital_admission_candidates: u64,
    pub hospital_admissions: u64,
    pub hospital_discharges: u64,
    pub hospitalized_people: usize,
    /// Completed logical profile-reservoir feedback rounds. This is the
    /// common per-worker count, not worker-count-multiplied work.
    pub profile_feedback_evaluations: u64,
    pub profile_reservoir_profiles: usize,
    pub unique_profiles: usize,
    pub active_profiles: usize,
    pub profile_bytes: usize,
    pub profiles_reclaimed: u64,
    pub calibration_collect_count: u64,
    pub calibration_profile_cells: u64,
    /// Sum of per-worker concurrent high-water marks for open B20 episodes.
    pub clinical_diagnostic_episode_high_water: usize,
    /// Sum of per-worker concurrent high-water marks for open B21/B22 episodes.
    pub clinical_sepsis_episode_high_water: usize,
    /// Sum of raw, pre-coalescing per-worker patch high-water marks.
    pub clinical_patch_high_water: usize,
    /// Reserved bytes for the two sparse open-episode frontiers.
    pub clinical_episode_capacity_bytes: usize,
    /// Reserved bytes for deferred, periodically coalesced retained-row patches.
    pub clinical_patch_capacity_bytes: usize,
    /// Reserved bytes for output-only treatment course contexts.
    pub clinical_treatment_context_capacity_bytes: usize,
    /// Reserved bytes for one output-only D16 effective-drug `u64` mask per
    /// live infection while retained clinical output is enabled.
    pub clinical_activity_snapshot_capacity_bytes: usize,
    /// Open ineffective sepsis episodes closed by the requested run horizon.
    pub clinical_horizon_censored: u64,
    pub daily_summaries: DailySummaryLog,
    pub activity_summaries: DailyActivitySummaryLog,
    pub testing_summaries: DailyTestingSummaryLog,
    pub infection_context_summaries: DailyInfectionContextSummaryLog,
    pub current_state_summaries: DailyCurrentStateSummaryLog,
    pub resistance_summaries: DailyResistanceSummaryLog,
    pub genotype_detail_summaries: DailyGenotypeDetailSummaryLog,
    #[cfg(feature = "v3-b17-mode-observer")]
    pub(crate) b17_mode_observer: Option<B17ModeObserverReport>,
    pub elapsed: Duration,
    pub workers: Vec<GenotypeEpochWorkerReport>,
    pub checksum: u64,
}

impl GenotypeEpochRunReport {
    pub fn worker_balance_percent(&self) -> f64 {
        let fastest = self
            .workers
            .iter()
            .map(|worker| worker.elapsed.as_secs_f64())
            .fold(f64::INFINITY, f64::min);
        let slowest = self
            .workers
            .iter()
            .map(|worker| worker.elapsed.as_secs_f64())
            .fold(0.0f64, f64::max);
        if !fastest.is_finite() || slowest == 0.0 {
            100.0
        } else {
            100.0 * fastest / slowest
        }
    }

    pub fn mechanism_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.mechanism_elapsed.as_secs_f64())
            .sum()
    }

    pub fn hgt_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.hgt_elapsed.as_secs_f64())
            .sum()
    }

    pub fn calibration_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.calibration_elapsed.as_secs_f64())
            .sum()
    }

    pub fn activity_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.activity_elapsed.as_secs_f64())
            .sum()
    }

    pub fn progression_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.progression_elapsed.as_secs_f64())
            .sum()
    }

    pub fn clinical_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.clinical_elapsed.as_secs_f64())
            .sum()
    }

    pub fn treatment_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.treatment_elapsed.as_secs_f64())
            .sum()
    }

    pub fn mortality_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.mortality_elapsed.as_secs_f64())
            .sum()
    }

    pub fn host_age_transition_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.host_age_transition_elapsed.as_secs_f64())
            .sum()
    }

    pub fn birth_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.birth_elapsed.as_secs_f64())
            .sum()
    }

    pub fn immunodeficiency_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.immunodeficiency_elapsed.as_secs_f64())
            .sum()
    }

    pub fn travel_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.travel_elapsed.as_secs_f64())
            .sum()
    }

    pub fn hospitalization_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.hospitalization_elapsed.as_secs_f64())
            .sum()
    }

    pub fn acquisition_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.acquisition_elapsed.as_secs_f64())
            .sum()
    }

    pub fn acquisition_infection_generation_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| {
                worker
                    .acquisition_infection_generation_elapsed
                    .as_secs_f64()
            })
            .sum()
    }

    pub fn acquisition_microbiome_generation_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| {
                worker
                    .acquisition_microbiome_generation_elapsed
                    .as_secs_f64()
            })
            .sum()
    }

    pub fn acquisition_microbiome_evaluation_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| {
                worker
                    .acquisition_microbiome_evaluation_elapsed
                    .as_secs_f64()
            })
            .sum()
    }

    pub fn acquisition_genotype_activation_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.acquisition_genotype_activation_elapsed.as_secs_f64())
            .sum()
    }

    pub fn acquisition_pair_commit_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.acquisition_pair_commit_elapsed.as_secs_f64())
            .sum()
    }

    pub fn acquisition_infection_application_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| {
                worker
                    .acquisition_infection_application_elapsed
                    .as_secs_f64()
            })
            .sum()
    }

    pub fn profile_exchange_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.profile_exchange_elapsed.as_secs_f64())
            .sum()
    }

    pub fn exchange_barrier_worker_seconds(&self) -> f64 {
        self.workers
            .iter()
            .map(|worker| worker.exchange_barrier_elapsed.as_secs_f64())
            .sum()
    }
}

struct WorkerHandle {
    tx: Sender<WorkerCommand>,
    join: Option<JoinHandle<()>>,
}

struct WorkerStartupReport {
    worker_id: usize,
    initialization_census: Option<Box<CurrentDemographyInitializationCensus>>,
    initialization_state: Option<Box<InitializedStateShardArtifact>>,
}

enum RunLifetime {
    Resumable,
    Terminal,
}

enum WorkerCommand {
    Run {
        config: GenotypeEpochRunConfig,
        final_day: Option<u32>,
        journeys: Option<journeys::Selection>,
        reply: Sender<GenotypeEpochWorkerReport>,
    },
    Stop,
}

#[derive(Default)]
#[repr(align(128))]
struct CachePaddedAtomicUsize(AtomicUsize);

impl CachePaddedAtomicUsize {
    fn new(value: usize) -> Self {
        Self(AtomicUsize::new(value))
    }
}

struct EpochBarrier {
    worker_group: Vec<usize>,
    group_parties: Vec<usize>,
    local_arrived: Vec<CachePaddedAtomicUsize>,
    local_generation: Vec<CachePaddedAtomicUsize>,
    global_arrived: CachePaddedAtomicUsize,
    global_generation: CachePaddedAtomicUsize,
    /// Check the runtime's shared fault flag while spinning so a surviving worker can
    /// leave a generation that lost a participant. Standalone fixtures use a flag that
    /// stays clear.
    fault: FaultSignal,
}

impl EpochBarrier {
    fn new(parties: usize) -> Self {
        Self::from_worker_groups(vec![0; parties])
    }

    /// Attach the fault signal shared by the runtime's workers.
    fn with_fault(mut self, fault: FaultSignal) -> Self {
        self.fault = fault;
        self
    }

    fn new_for_pinned_cpus(cpu_ids: &[usize]) -> Self {
        assert!(!cpu_ids.is_empty());
        let nodes = cpu_ids
            .iter()
            .copied()
            .map(numa_node_for_cpu)
            .collect::<Vec<Option<usize>>>();
        if nodes.iter().any(Option::is_none) {
            return Self::new(cpu_ids.len());
        }
        let mut unique_nodes = Vec::new();
        let worker_group = nodes
            .into_iter()
            .map(|node| {
                let node = node.expect("NUMA node presence was checked");
                unique_nodes
                    .iter()
                    .position(|&candidate| candidate == node)
                    .unwrap_or_else(|| {
                        unique_nodes.push(node);
                        unique_nodes.len() - 1
                    })
            })
            .collect();
        Self::from_worker_groups(worker_group)
    }

    fn from_worker_groups(worker_group: Vec<usize>) -> Self {
        assert!(!worker_group.is_empty());
        let group_count = worker_group.iter().copied().max().unwrap_or(0) + 1;
        let mut group_parties = vec![0usize; group_count];
        for &group in &worker_group {
            group_parties[group] += 1;
        }
        assert!(group_parties.iter().all(|&parties| parties > 0));
        Self {
            worker_group,
            group_parties,
            local_arrived: (0..group_count)
                .map(|_| CachePaddedAtomicUsize::new(0))
                .collect(),
            local_generation: (0..group_count)
                .map(|_| CachePaddedAtomicUsize::new(0))
                .collect(),
            global_arrived: CachePaddedAtomicUsize::new(0),
            global_generation: CachePaddedAtomicUsize::new(0),
            fault: FaultSignal::new(),
        }
    }

    /// Executes `last` while every other worker remains at the epoch boundary.
    fn wait_with_last(&self, worker_id: usize, last: impl FnOnce()) -> bool {
        let group = self.worker_group[worker_id];
        let local_generation = self.local_generation[group].0.load(Ordering::Acquire);
        if self.local_arrived[group].0.fetch_add(1, Ordering::AcqRel) + 1
            != self.group_parties[group]
        {
            spin_until_generation_changes(
                &self.local_generation[group].0,
                local_generation,
                &self.fault,
                "epoch barrier (local group)",
            );
            return false;
        }

        let global_generation = self.global_generation.0.load(Ordering::Acquire);
        let was_last = if self.global_arrived.0.fetch_add(1, Ordering::AcqRel) + 1
            == self.group_parties.len()
        {
            last();
            self.global_arrived.0.store(0, Ordering::Relaxed);
            self.global_generation.0.fetch_add(1, Ordering::Release);
            true
        } else {
            spin_until_generation_changes(
                &self.global_generation.0,
                global_generation,
                &self.fault,
                "epoch barrier (global)",
            );
            false
        };

        self.local_arrived[group].0.store(0, Ordering::Relaxed);
        self.local_generation[group]
            .0
            .fetch_add(1, Ordering::Release);
        was_last
    }
}

/// A frozen row has one partition per logical owner. Any worker reaching the
/// exchange may claim any number of partitions, including none. Claims only
/// assign disjoint ranges. Publication and completion provide the ordering.
#[derive(Default)]
struct ReductionQueue {
    next: CachePaddedAtomicUsize,
    completed: CachePaddedAtomicUsize,
}

impl ReductionQueue {
    fn reset(&self) {
        self.next.0.store(0, Ordering::Relaxed);
        self.completed.0.store(0, Ordering::Relaxed);
    }

    fn claim(&self, partitions: usize) -> Option<usize> {
        // Most late arrivals find an empty queue. Avoid writing its cache line.
        if self.next.0.load(Ordering::Relaxed) >= partitions {
            return None;
        }
        let owner = self.next.0.fetch_add(1, Ordering::Relaxed);
        (owner < partitions).then_some(owner)
    }

    /// Return true to the unique worker that finished the row. No worker has
    /// to wait here for a different worker to finish a claimed partition.
    fn drain(&self, partitions: usize, reduce: impl Fn(usize)) -> bool {
        let mut count = 0;
        while let Some(owner) = self.claim(partitions) {
            reduce(owner);
            count += 1;
        }
        // Publish once per participating worker. The final RMW acquires the
        // writes to every partition before its caller reads the whole row.
        count != 0 && self.completed.0.fetch_add(count, Ordering::AcqRel) + count == partitions
    }
}

struct PipelinedEpochExchange {
    parties: usize,
    published: CachePaddedAtomicUsize,
    ready_generation: CachePaddedAtomicUsize,
    committed_generation: CachePaddedAtomicUsize,
    profile_pairs_completed: CachePaddedAtomicUsize,
    daily: ReductionQueue,
    genotype: ReductionQueue,
    regional: ReductionQueue,
    summaries_committed: CachePaddedAtomicUsize,
    commit_claimed: CachePaddedAtomicUsize,
    /// The runtime shares this fault flag across workers. Standalone fixtures use a flag
    /// that stays clear.
    fault: FaultSignal,
}

impl PipelinedEpochExchange {
    const SUMMARY_COUNT: usize = 3;

    fn new(parties: usize) -> Self {
        assert!(parties > 0);
        Self {
            parties,
            published: CachePaddedAtomicUsize::new(0),
            ready_generation: CachePaddedAtomicUsize::new(0),
            committed_generation: CachePaddedAtomicUsize::new(0),
            profile_pairs_completed: CachePaddedAtomicUsize::new(0),
            daily: ReductionQueue::default(),
            genotype: ReductionQueue::default(),
            regional: ReductionQueue::default(),
            summaries_committed: CachePaddedAtomicUsize::new(0),
            commit_claimed: CachePaddedAtomicUsize::new(0),
            fault: FaultSignal::new(),
        }
    }

    /// Attach the fault signal shared by the runtime's workers.
    fn with_fault(mut self, fault: FaultSignal) -> Self {
        self.fault = fault;
        self
    }

    fn publish_arrive(&self, last: impl FnOnce()) -> usize {
        let target = self.committed_generation.0.load(Ordering::Acquire) + 1;
        debug_assert_eq!(
            target,
            self.ready_generation.0.load(Ordering::Acquire) + 1,
            "workers must commit one exchange before publishing the next"
        );
        if self.published.0.fetch_add(1, Ordering::AcqRel) + 1 == self.parties {
            last();
            self.profile_pairs_completed.0.store(0, Ordering::Relaxed);
            // Every worker has left the previous exchange before publishing
            // again, including workers that previously found no work left.
            self.daily.reset();
            self.genotype.reset();
            self.regional.reset();
            self.summaries_committed.0.store(0, Ordering::Relaxed);
            self.commit_claimed.0.store(0, Ordering::Relaxed);
            self.published.0.store(0, Ordering::Relaxed);
            self.ready_generation.0.store(target, Ordering::Release);
        }
        target
    }

    fn wait_until_ready(&self, target: usize) {
        spin_until_generation_reaches(
            &self.ready_generation.0,
            target,
            &self.fault,
            "pipelined exchange (ready)",
        );
    }

    /// These logs use independent frozen slots and disjoint destinations.
    /// A worker that runs out of partitions can move on immediately, while
    /// the worker finishing each row appends it to that log in epoch order.
    fn reduce_summaries(
        &self,
        epoch: u64,
        daily: &DailySummaryExchange,
        genotype: &SummaryExchange,
        regional: &RegionalResistanceExchange,
    ) {
        if self.daily.drain(self.parties, |owner| daily.reduce(owner)) {
            daily.commit(epoch);
            self.summaries_committed.0.fetch_add(1, Ordering::AcqRel);
        }
        if self.genotype.drain(self.parties, |owner| {
            genotype.reduce(owner);
        }) {
            genotype.commit(epoch);
            self.summaries_committed.0.fetch_add(1, Ordering::AcqRel);
        }
        if self.regional.drain(self.parties, |owner| {
            regional.reduce_partition(owner, epoch)
        }) {
            regional.commit_partitioned(epoch);
            self.summaries_committed.0.fetch_add(1, Ordering::AcqRel);
        }
    }

    fn wait_for_summaries(&self) {
        spin_until_generation_reaches(
            &self.summaries_committed.0,
            Self::SUMMARY_COUNT,
            &self.fault,
            "pipelined exchange (summary)",
        );
    }

    fn wait_until_committed(&self, target: usize) {
        spin_until_generation_reaches(
            &self.committed_generation.0,
            target,
            &self.fault,
            "pipelined exchange (committed)",
        );
    }
}

fn spin_until_generation_changes(
    generation: &AtomicUsize,
    observed: usize,
    fault: &FaultSignal,
    wait: &'static str,
) {
    let mut spins = 0usize;
    while generation.load(Ordering::Acquire) == observed {
        fault.abort_if_set(wait);
        std::hint::spin_loop();
        spins += 1;
        if spins & 0x3FFF == 0 {
            std::thread::yield_now();
        }
    }
}

fn spin_until_generation_reaches(
    generation: &AtomicUsize,
    target: usize,
    fault: &FaultSignal,
    wait: &'static str,
) {
    let mut spins = 0usize;
    while generation.load(Ordering::Acquire) < target {
        fault.abort_if_set(wait);
        std::hint::spin_loop();
        spins += 1;
        if spins & 0x3FFF == 0 {
            std::thread::yield_now();
        }
    }
}

struct PublishedResistanceContextDeltas {
    entries: Vec<ResistanceContextDelta>,
    owner_offsets: Vec<usize>,
}

impl PublishedResistanceContextDeltas {
    fn new(worker_count: usize) -> Self {
        Self {
            entries: Vec::new(),
            owner_offsets: vec![0; worker_count + 1],
        }
    }

    fn publish(
        &mut self,
        deltas: &[ResistanceContextDelta],
        worker_count: usize,
        pair_count: usize,
    ) {
        self.entries.clear();
        self.entries.extend_from_slice(deltas);
        debug_assert!(self
            .entries
            .windows(2)
            .all(|window| window[0].pair < window[1].pair));
        let mut cursor = 0usize;
        self.owner_offsets[0] = 0;
        for owner in 0..worker_count {
            let end_pair = pair_count * (owner + 1) / worker_count;
            while cursor < self.entries.len() && (self.entries[cursor].pair as usize) < end_pair {
                debug_assert!((self.entries[cursor].pair as usize) < pair_count);
                cursor += 1;
            }
            self.owner_offsets[owner + 1] = cursor;
        }
        debug_assert_eq!(cursor, self.entries.len());
    }
}

struct PublishedMechanismDeltas {
    entries: Vec<MechanismCountDelta>,
    owner_offsets: Vec<usize>,
}

impl PublishedMechanismDeltas {
    fn new(worker_count: usize) -> Self {
        Self {
            entries: Vec::new(),
            owner_offsets: vec![0; worker_count + 1],
        }
    }

    fn publish(&mut self, deltas: &[MechanismCountDelta], worker_count: usize, cell_count: usize) {
        self.entries.clear();
        self.entries.extend_from_slice(deltas);
        debug_assert!(self
            .entries
            .windows(2)
            .all(|window| window[0].cell < window[1].cell));
        let mut cursor = 0usize;
        self.owner_offsets[0] = 0;
        for owner in 0..worker_count {
            let end_cell = cell_count * (owner + 1) / worker_count;
            while cursor < self.entries.len() && (self.entries[cursor].cell as usize) < end_cell {
                debug_assert!((self.entries[cursor].cell as usize) < cell_count);
                cursor += 1;
            }
            self.owner_offsets[owner + 1] = cursor;
        }
        debug_assert_eq!(cursor, self.entries.len());
    }
}

struct RegionalResistanceRow {
    epoch: u64,
    infected: Vec<u64>,
    positive: Vec<u64>,
    sum_q: Vec<u64>,
}

enum RegionalWrite {
    Counts(RegionalResistanceRow),
    Fragments(u64, Vec<RegionalResistanceFragment>),
}

// The two pair planes share the same writes. Keep one marker per 32 pairs
// so a sparse snapshot need not clear and transfer both entire planes.
const REGIONAL_PAIR_BLOCK: usize = 32;

struct RegionalWorkerSlot<'a> {
    infected: &'a mut [u64],
    positive: &'a mut [u64],
    sum_q: &'a mut [u64],
    touched: &'a [AtomicBool],
}

impl<'a> RegionalWorkerSlot<'a> {
    fn reset(&mut self) {
        self.infected.fill(0);
        for (block, touched) in self.touched.iter().enumerate() {
            if touched.load(Ordering::Relaxed) {
                let start = block * REGIONAL_PAIR_BLOCK;
                let end = (start + REGIONAL_PAIR_BLOCK).min(self.positive.len());
                self.positive[start..end].fill(0);
                self.sum_q[start..end].fill(0);
                touched.store(false, Ordering::Relaxed);
            }
        }
    }

    #[inline]
    fn add_pair(&mut self, index: usize, q: u64) {
        self.touched[index / REGIONAL_PAIR_BLOCK].store(true, Ordering::Relaxed);
        self.sum_q[index] = self.sum_q[index]
            .checked_add(q)
            .expect("regional resistance sum overflow");
        self.positive[index] += 1;
    }

    #[cfg(test)]
    fn dense(self) -> (&'a mut [u64], &'a mut [u64], &'a mut [u64]) {
        // Fixtures that inject arbitrary values can write either plane.
        for touched in self.touched {
            touched.store(true, Ordering::Relaxed);
        }
        (self.infected, self.positive, self.sum_q)
    }
}

struct RegionalResistanceSlots {
    infected: Vec<UnsafeCell<u64>>,
    positive: Vec<UnsafeCell<u64>>,
    sum_q: Vec<UnsafeCell<u64>>,
    // The owner alone sets and clears its markers. The same publication
    // and commit barriers as the values order their relaxed accesses.
    touched: Vec<AtomicBool>,
    // Each slot owns a consecutive range of complete region/bacteria groups.
    // The final reducer transfers one row of validated bytes to the writer.
    partitions: Vec<Mutex<Option<RegionalResistanceFragment>>>,
}

struct ScopedDeathRow {
    epoch: u64,
    cells: Vec<u64>,
}

struct ScopedDeathSlots {
    cells: Vec<UnsafeCell<u64>>,
}

struct RegionalResistanceExchange {
    worker_count: usize,
    infected_cells: usize,
    pair_cells: usize,
    drug_count: usize,
    slots: OnceLock<RegionalResistanceSlots>,
    sender: Mutex<Option<mpsc::SyncSender<RegionalWrite>>>,
    writer: Mutex<Option<JoinHandle<Result<RegionalResistanceOutputAttestation, String>>>>,
    scoped_death_slots: OnceLock<ScopedDeathSlots>,
    scoped_death_sender: Mutex<Option<mpsc::SyncSender<ScopedDeathRow>>>,
    scoped_death_writer: Mutex<Option<JoinHandle<Result<ScopedDeathOutputAttestation, String>>>>,
    scoped_death_error: Mutex<Option<String>>,
}

// Each worker exclusively writes its indexed slot until publication. Reducers
// read frozen slots only after publication and finish before commit releases
// the workers. Only the committer reads and resets the scoped-death slots.
unsafe impl Sync for RegionalResistanceSlots {}
unsafe impl Sync for ScopedDeathSlots {}

impl RegionalResistanceExchange {
    fn new(worker_count: usize, bacteria_count: usize, drug_count: usize) -> Self {
        Self {
            worker_count,
            infected_cells: 6 * bacteria_count,
            pair_cells: 6 * bacteria_count * drug_count,
            drug_count,
            slots: OnceLock::new(),
            sender: Mutex::new(None),
            writer: Mutex::new(None),
            scoped_death_slots: OnceLock::new(),
            scoped_death_sender: Mutex::new(None),
            scoped_death_writer: Mutex::new(None),
            scoped_death_error: Mutex::new(None),
        }
    }

    fn enable(&self, file: File, run_id: u32) {
        self.enable_writer(file, run_id);
    }

    fn enable_writer<W: Write + Send + 'static>(&self, output: W, run_id: u32) {
        let slot_infected = self.worker_count * self.infected_cells;
        let slot_pairs = self.worker_count * self.pair_cells;
        self.slots
            .set(RegionalResistanceSlots {
                infected: (0..slot_infected).map(|_| UnsafeCell::new(0)).collect(),
                positive: (0..slot_pairs).map(|_| UnsafeCell::new(0)).collect(),
                sum_q: (0..slot_pairs).map(|_| UnsafeCell::new(0)).collect(),
                touched: (0..self.worker_count * self.pair_cells.div_ceil(REGIONAL_PAIR_BLOCK))
                    .map(|_| AtomicBool::new(false))
                    .collect(),
                partitions: (0..self.worker_count).map(|_| Mutex::new(None)).collect(),
            })
            .unwrap_or_else(|_| panic!("regional resistance output may be enabled only once"));
        let (sender, receiver) = mpsc::sync_channel::<RegionalWrite>(1);
        let writer = thread::spawn(move || {
            let mut stream = match RegionalResistanceOutputStream::new(output, run_id) {
                Ok(stream) => stream,
                Err(error) => {
                    let first_error = error.to_string();
                    for _ in receiver {}
                    return Err(first_error);
                }
            };
            let mut first_error = None;
            for row in receiver {
                if first_error.is_none() {
                    let result = match row {
                        RegionalWrite::Counts(counts) => stream.write_row(
                            counts.epoch,
                            &counts.infected,
                            &counts.positive,
                            &counts.sum_q,
                        ),
                        RegionalWrite::Fragments(epoch, parts) => {
                            stream.write_fragments(epoch, &parts)
                        }
                    };
                    if let Err(error) = result {
                        first_error = Some(error.to_string());
                    }
                }
            }
            if let Some(error) = first_error {
                Err(error)
            } else {
                stream.finish().map_err(|error| error.to_string())
            }
        });
        *self.sender.lock().expect("regional sender lock poisoned") = Some(sender);
        *self.writer.lock().expect("regional writer lock poisoned") = Some(writer);
    }

    fn enabled(&self) -> bool {
        self.slots.get().is_some()
    }

    fn enable_scoped_deaths<W: Write + Send + 'static>(
        &self,
        output: W,
        identity: ScopedDeathOutputIdentity,
    ) -> Result<(), String> {
        let slot_cells = self
            .worker_count
            .checked_mul(SCOPED_DEATH_CELL_COUNT)
            .ok_or_else(|| "scoped-death worker storage size overflowed".to_owned())?;
        self.scoped_death_slots
            .set(ScopedDeathSlots {
                cells: (0..slot_cells).map(|_| UnsafeCell::new(0)).collect(),
            })
            .map_err(|_| "scoped-death output may be enabled only once".to_owned())?;
        let (sender, receiver) = mpsc::sync_channel::<ScopedDeathRow>(1);
        let writer = thread::spawn(move || {
            let mut stream = match ScopedDeathOutputStream::new(output, identity) {
                Ok(stream) => stream,
                Err(error) => {
                    let first_error = error.to_string();
                    for _ in receiver {}
                    return Err(first_error);
                }
            };
            let mut first_error = None;
            for row in receiver {
                if first_error.is_none() {
                    if let Err(error) = stream.write_row(row.epoch, &row.cells) {
                        first_error = Some(error.to_string());
                    }
                }
            }
            if let Some(error) = first_error {
                Err(error)
            } else {
                stream.finish().map_err(|error| error.to_string())
            }
        });
        *self
            .scoped_death_sender
            .lock()
            .map_err(|_| "scoped-death sender lock poisoned".to_owned())? = Some(sender);
        *self
            .scoped_death_writer
            .lock()
            .map_err(|_| "scoped-death writer lock poisoned".to_owned())? = Some(writer);
        Ok(())
    }

    #[inline]
    fn scoped_deaths_enabled(&self) -> bool {
        self.scoped_death_slots.get().is_some()
    }

    fn record_scoped_death(&self, worker: usize, region: usize, age: usize, cause: usize) {
        let Some(slots) = self.scoped_death_slots.get() else {
            return;
        };
        let local = if worker < self.worker_count
            && region < SCOPED_DEATH_REGION_NAMES.len()
            && age < SCOPED_DEATH_AGE_NAMES.len()
            && cause < SCOPED_DEATH_CAUSE_NAMES.len()
        {
            scoped_death_cell_index(region, age, cause)
        } else {
            self.set_scoped_death_error(format!(
                "scoped-death observation index is invalid: worker={worker}, region={region}, age={age}, cause={cause}"
            ));
            return;
        };
        let index = worker * SCOPED_DEATH_CELL_COUNT + local;
        // SAFETY: one worker owns its indexed slot until the publication
        // barrier. The global-last committer reads and resets it only after
        // every worker has arrived.
        let cell = unsafe { &mut *slots.cells[index].get() };
        match cell.checked_add(1) {
            Some(value) => *cell = value,
            None => self.set_scoped_death_error(format!(
                "scoped-death worker cell overflowed: worker={worker}, region={region}, age={age}, cause={cause}"
            )),
        }
    }

    fn set_scoped_death_error(&self, message: String) {
        if let Ok(mut error) = self.scoped_death_error.lock() {
            if error.is_none() {
                *error = Some(message);
            }
        }
    }

    unsafe fn slot_mut(&self, worker: usize) -> RegionalWorkerSlot<'_> {
        assert!(worker < self.worker_count);
        let slots = self.slots.get().expect("regional slots enabled");
        let infected_start = worker * self.infected_cells;
        let pair_start = worker * self.pair_cells;
        let blocks = self.pair_cells.div_ceil(REGIONAL_PAIR_BLOCK);
        RegionalWorkerSlot {
            infected: std::slice::from_raw_parts_mut(
                slots.infected.as_ptr().add(infected_start).cast::<u64>() as *mut u64,
                self.infected_cells,
            ),
            positive: std::slice::from_raw_parts_mut(
                slots.positive.as_ptr().add(pair_start).cast::<u64>() as *mut u64,
                self.pair_cells,
            ),
            sum_q: std::slice::from_raw_parts_mut(
                slots.sum_q.as_ptr().add(pair_start).cast::<u64>() as *mut u64,
                self.pair_cells,
            ),
            touched: &slots.touched[worker * blocks..(worker + 1) * blocks],
        }
    }

    fn reduce_partition(&self, owner: usize, epoch: u64) {
        let Some(slots) = self.slots.get() else {
            return;
        };
        // With a single worker, keep formatting off the model thread.
        if self.worker_count == 1 {
            return;
        }
        // Format while the counts are local to the reducer. A failed reduction
        // or validation leaves this slot empty so the original serial route
        // reports the first error in worker and cell order.
        let first = self.infected_cells * owner / self.worker_count;
        let fragment = self
            .reduce_range(slots, epoch, owner, self.worker_count)
            .ok()
            .and_then(|row| {
                RegionalResistanceFragment::encode(
                    epoch,
                    first,
                    &row.infected,
                    &row.positive,
                    &row.sum_q,
                )
                .ok()
            });
        *slots.partitions[owner]
            .lock()
            .expect("regional partition lock poisoned") = fragment;
    }

    fn take_partitions(
        &self,
        slots: &RegionalResistanceSlots,
        epoch: u64,
    ) -> Option<RegionalWrite> {
        let mut parts = Vec::with_capacity(self.worker_count);
        // Drain all slots even on failure, so replay cannot leave stale data.
        for partition in &slots.partitions {
            let Some(part) = partition
                .lock()
                .expect("regional partition lock poisoned")
                .take()
            else {
                continue;
            };
            assert_eq!(part.epoch(), epoch, "stale regional partition");
            parts.push(part);
        }
        (parts.len() == self.worker_count).then_some(RegionalWrite::Fragments(epoch, parts))
    }

    fn reduce_range(
        &self,
        slots: &RegionalResistanceSlots,
        epoch: u64,
        owner: usize,
        owners: usize,
    ) -> Result<RegionalResistanceRow, &'static str> {
        let infected_start = self.infected_cells * owner / owners;
        let infected_end = self.infected_cells * (owner + 1) / owners;
        // Keep each denominator and all its drug pairs on the same reducer.
        let pair_start = infected_start * self.drug_count;
        let pair_end = infected_end * self.drug_count;
        let mut row = RegionalResistanceRow {
            epoch,
            infected: vec![0; infected_end - infected_start],
            positive: vec![0; pair_end - pair_start],
            sum_q: vec![0; pair_end - pair_start],
        };
        // SAFETY: all workers have published, and cannot reuse these slots
        // until every reducer and the sole committer have finished reading.
        let read = |cell: &UnsafeCell<u64>| unsafe { *cell.get() };
        // Two operands below 2^63 always fit when added. OR the operands
        // across the plane to keep the common loop to adds and bitwise ORs.
        // A set high bit requests an exact check before the next worker.
        let add_and_flag = |totals: &mut [u64], cells: &[UnsafeCell<u64>]| {
            assert_eq!(totals.len(), cells.len());
            let mut operands = 0u64;
            for (total, cell) in totals.iter_mut().zip(cells) {
                let value = read(cell);
                operands |= *total | value;
                *total = total.wrapping_add(value);
            }
            operands >> 63 != 0
        };
        for worker in 0..self.worker_count {
            let start = worker * self.infected_cells;
            let infected = &slots.infected[start + infected_start..start + infected_end];
            // A wrapped unsigned sum is smaller than either addend.
            if add_and_flag(&mut row.infected, infected) {
                for (&sum, cell) in row.infected.iter().zip(infected) {
                    if sum < read(cell) {
                        return Err("regional infected reduction overflow");
                    }
                }
            }

            let start = worker * self.pair_cells;
            let blocks = self.pair_cells.div_ceil(REGIONAL_PAIR_BLOCK);
            let touched = &slots.touched[worker * blocks..(worker + 1) * blocks];
            let mut first = pair_start;
            while first < pair_end {
                // Keep the serial route and the overflow replay dense. A
                // partition can start or end inside a marked block. Coalesce
                // consecutive marked blocks for the existing vector loop.
                let mut end = pair_end;
                if owners != 1 {
                    let block = first / REGIONAL_PAIR_BLOCK;
                    end = ((block + 1) * REGIONAL_PAIR_BLOCK).min(pair_end);
                    if !touched[block].load(Ordering::Relaxed) {
                        first = end;
                        continue;
                    }
                    while end < pair_end
                        && touched[end / REGIONAL_PAIR_BLOCK].load(Ordering::Relaxed)
                    {
                        end = (end + REGIONAL_PAIR_BLOCK).min(pair_end);
                    }
                }
                let positive = &slots.positive[start + first..start + end];
                let sum_q = &slots.sum_q[start + first..start + end];
                let out = first - pair_start..end - pair_start;
                let positive_totals = &mut row.positive[out.clone()];
                let sum_totals = &mut row.sum_q[out];
                let check_positive = add_and_flag(positive_totals, positive);
                let check_sum = add_and_flag(sum_totals, sum_q);
                if check_positive || check_sum {
                    // Check both planes in pair order to preserve the first error.
                    for pair in 0..positive.len() {
                        if positive_totals[pair] < read(&positive[pair]) {
                            return Err("regional positive reduction overflow");
                        }
                        if sum_totals[pair] < read(&sum_q[pair]) {
                            return Err("regional sum reduction overflow");
                        }
                    }
                }
                first = end;
            }
        }
        Ok(row)
    }

    fn commit(&self, epoch: u64) {
        self.commit_regional_resistance(epoch, false);
        self.commit_scoped_deaths(epoch);
    }

    fn commit_partitioned(&self, epoch: u64) {
        self.commit_regional_resistance(epoch, self.worker_count > 1);
        self.commit_scoped_deaths(epoch);
    }

    fn commit_regional_resistance(&self, epoch: u64, partitioned: bool) {
        let Some(slots) = self.slots.get() else {
            return;
        };
        let row = if partitioned {
            self.take_partitions(slots, epoch)
        } else {
            None
        }
        .unwrap_or_else(|| {
            // Serial schedules and replay share the original order of workers,
            // infected counts, interleaved pair checks and writer validation.
            RegionalWrite::Counts(
                self.reduce_range(slots, epoch, 0, 1)
                    .unwrap_or_else(|message| panic!("{message}")),
            )
        });
        self.sender
            .lock()
            .expect("regional sender lock poisoned")
            .as_ref()
            .expect("regional writer enabled")
            .send(row)
            .expect("regional writer failed while the model was running");
    }

    fn commit_scoped_deaths(&self, epoch: u64) {
        let Some(slots) = self.scoped_death_slots.get() else {
            return;
        };
        if self
            .scoped_death_error
            .lock()
            .map_or(true, |error| error.is_some())
        {
            return;
        }
        let mut row = ScopedDeathRow {
            epoch,
            cells: vec![0; SCOPED_DEATH_CELL_COUNT],
        };
        for worker in 0..self.worker_count {
            for cell in 0..SCOPED_DEATH_CELL_COUNT {
                let index = worker * SCOPED_DEATH_CELL_COUNT + cell;
                let value = unsafe { *slots.cells[index].get() };
                unsafe { *slots.cells[index].get() = 0 };
                let Some(reduced) = row.cells[cell].checked_add(value) else {
                    self.set_scoped_death_error(format!(
                        "scoped-death reduction overflowed at epoch={epoch}, cell={cell}"
                    ));
                    return;
                };
                row.cells[cell] = reduced;
            }
        }
        let sender = match self.scoped_death_sender.lock() {
            Ok(sender) => sender,
            Err(_) => {
                self.set_scoped_death_error("scoped-death sender lock poisoned".to_owned());
                return;
            }
        };
        let Some(sender) = sender.as_ref() else {
            self.set_scoped_death_error("scoped-death writer is unavailable".to_owned());
            return;
        };
        if sender.send(row).is_err() {
            self.set_scoped_death_error(
                "scoped-death writer stopped while the model was running".to_owned(),
            );
        }
    }

    fn finish(&self) -> Result<Option<RegionalResistanceOutputAttestation>, String> {
        if !self.enabled() {
            return Ok(None);
        }
        self.sender
            .lock()
            .map_err(|_| "regional sender lock poisoned".to_owned())?
            .take();
        let writer = self
            .writer
            .lock()
            .map_err(|_| "regional writer lock poisoned".to_owned())?
            .take()
            .ok_or_else(|| "regional writer missing".to_owned())?;
        writer
            .join()
            .map_err(|_| "regional writer thread panicked".to_owned())?
            .map(Some)
    }

    fn finish_scoped_deaths(&self) -> Result<Option<ScopedDeathOutputAttestation>, String> {
        if !self.scoped_deaths_enabled() {
            return Ok(None);
        }
        self.scoped_death_sender
            .lock()
            .map_err(|_| "scoped-death sender lock poisoned".to_owned())?
            .take();
        let writer = self
            .scoped_death_writer
            .lock()
            .map_err(|_| "scoped-death writer lock poisoned".to_owned())?
            .take()
            .ok_or_else(|| "scoped-death writer missing".to_owned())?;
        let writer_result = writer
            .join()
            .map_err(|_| "scoped-death writer thread panicked".to_owned())?;
        if let Some(error) = self
            .scoped_death_error
            .lock()
            .map_err(|_| "scoped-death error lock poisoned".to_owned())?
            .take()
        {
            return Err(error);
        }
        writer_result.map(Some)
    }

    #[cfg(test)]
    fn retained_u64_cells(&self) -> usize {
        self.slots.get().map_or(0, |slots| {
            slots.infected.len() + slots.positive.len() + slots.sum_q.len()
        })
    }

    #[cfg(test)]
    fn retained_scoped_death_u64_cells(&self) -> usize {
        self.scoped_death_slots
            .get()
            .map_or(0, |slots| slots.cells.len())
    }
}

#[cfg(test)]
mod regional_resistance_exchange_tests {
    use super::*;
    use std::fs;
    use std::io;
    use std::sync::atomic::{AtomicBool, Ordering};

    fn output_path(label: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!(
            "amr-f19-{label}-{}-{}.csv",
            std::process::id(),
            std::thread::current()
                .name()
                .unwrap_or("thread")
                .replace(':', "_")
        ))
    }

    #[test]
    fn disabled_allocates_no_tensor_and_enabled_storage_is_horizon_bounded() {
        let exchange = RegionalResistanceExchange::new(4, 42, 62);
        assert_eq!(exchange.retained_u64_cells(), 0);
        assert_eq!(exchange.retained_scoped_death_u64_cells(), 0);
        assert!(exchange.finish().unwrap().is_none());

        let path = output_path("bounded");
        let file = File::options()
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        exchange.enable(file, 190001);
        let expected_cells = 4 * (6 * 42 + 2 * 6 * 42 * 62);
        assert_eq!(exchange.retained_u64_cells(), expected_cells);
        for epoch in 0..64 {
            for worker in 0..4 {
                let (infected, positive, sum_q) = unsafe { exchange.slot_mut(worker) }.dense();
                infected.fill(0);
                positive.fill(0);
                sum_q.fill(0);
                infected[0] = 1;
            }
            exchange.commit(epoch);
            assert_eq!(exchange.retained_u64_cells(), expected_cells);
        }
        let attestation = exchange.finish().unwrap().unwrap();
        assert_eq!(attestation.rows, 64);
        assert_eq!(fs::read_to_string(&path).unwrap().lines().count(), 65);
        fs::remove_file(path).unwrap();
    }

    #[test]
    fn regional_partitions_match_serial_rows_and_release_scratch() {
        let exchange = RegionalResistanceExchange::new(48, 42, 62);
        exchange.enable_writer(io::sink(), 1);
        let mut expected = RegionalResistanceOutputStream::new(io::sink(), 1).unwrap();
        let width = exchange.infected_cells + 2 * exchange.pair_cells;
        for epoch in 0..4 {
            for worker in 0..exchange.worker_count {
                // SAFETY: all publishers run on this thread before the scoped reducers.
                let mut slot = unsafe { exchange.slot_mut(worker) };
                if epoch >= 2 {
                    // Dense -> sparse -> empty. Compare with the dense serial read,
                    // including the tail block and a split through a marked block.
                    slot.reset();
                    assert!(slot.infected.iter().all(|&v| v == 0));
                    assert!(slot
                        .positive
                        .iter()
                        .chain(slot.sum_q.iter())
                        .all(|&v| v == 0));
                    assert!(slot.touched.iter().all(|bit| !bit.load(Ordering::Relaxed)));
                    if epoch == 2 && worker % 3 != 0 {
                        slot.infected.fill(2);
                        // A represented positive with zero sum in its own block.
                        slot.add_pair(96, 0);
                        // The first of 48 reducers owns 5 groups of 62 drugs.
                        // Block 9 spans the boundary between pairs 309 and 310.
                        for index in [0, 31, 32, 309, 310, 310, exchange.pair_cells - 1] {
                            slot.add_pair(index, worker as u64 + 1);
                        }
                    }
                    continue;
                }
                let (infected, positive, sum_q) = slot.dense();
                for (index, count) in infected.iter_mut().enumerate() {
                    *count = 8 + (index + worker) as u64 + epoch;
                }
                for pair in 0..positive.len() {
                    positive[pair] = ((pair + worker) as u64 + epoch) % 8;
                    sum_q[pair] = positive[pair] * (pair as u64 + 1);
                }
            }
            let slots = exchange.slots.get().unwrap();
            let serial = exchange.reduce_range(slots, epoch, 0, 1).unwrap();
            if epoch == 2 {
                assert_eq!((serial.positive[96], serial.sum_q[96]), (32, 0));
                assert_eq!(&serial.positive[309..=310], &[32, 64]);
                assert_eq!(&serial.sum_q[309..=310], &[800, 1600]);
            }
            expected
                .write_row(epoch, &serial.infected, &serial.positive, &serial.sum_q)
                .unwrap();
            thread::scope(|scope| {
                let shared = &exchange;
                for owner in (0..shared.worker_count).rev() {
                    scope.spawn(move || shared.reduce_partition(owner, epoch));
                }
            });
            assert_eq!(exchange.retained_u64_cells(), exchange.worker_count * width);
            assert!(slots
                .partitions
                .iter()
                .all(|part| part.lock().unwrap().is_some()));
            exchange.commit_partitioned(epoch);
            assert!(slots
                .partitions
                .iter()
                .all(|part| part.lock().unwrap().is_none()));
            assert_eq!(exchange.retained_u64_cells(), exchange.worker_count * width);
        }
        assert_eq!(
            exchange.finish().unwrap().unwrap(),
            expected.finish().unwrap()
        );
    }

    #[test]
    fn regional_single_worker_keeps_serial_rows_without_fragments() {
        let exchange = RegionalResistanceExchange::new(1, 42, 62);
        exchange.enable_writer(io::sink(), 1);
        let mut expected = RegionalResistanceOutputStream::new(io::sink(), 1).unwrap();
        for epoch in 0..2 {
            // SAFETY: the sole publisher finishes before reduction or commit.
            let mut slot = unsafe { exchange.slot_mut(0) };
            slot.reset();
            if epoch == 0 {
                slot.infected[4] = 1;
                slot.add_pair(309, 13);
            }
            expected
                .write_row(epoch, slot.infected, slot.positive, slot.sum_q)
                .unwrap();
            exchange.reduce_partition(0, epoch);
            let slots = exchange.slots.get().unwrap();
            assert!(slots.partitions[0].lock().unwrap().is_none());
            exchange.commit_partitioned(epoch);
        }
        assert_eq!(
            exchange.finish().unwrap().unwrap(),
            expected.finish().unwrap()
        );
    }

    #[test]
    fn regional_fragment_validation_replays_in_pair_order_and_drains_the_writer() {
        let exchange = RegionalResistanceExchange::new(3, 42, 62);
        exchange.enable_writer(io::sink(), 1);
        // SAFETY: this test owns the slots outside reduction and commit.
        let (_, positive, sum_q) = unsafe { exchange.slot_mut(0) }.dense();
        positive[0] = 1;
        *sum_q.last_mut().unwrap() = 1;
        for owner in (0..exchange.worker_count).rev() {
            exchange.reduce_partition(owner, 17);
        }
        let slots = exchange.slots.get().unwrap();
        assert!(slots.partitions[2].lock().unwrap().is_none());
        assert!(slots.partitions[1].lock().unwrap().is_some());
        assert!(slots.partitions[0].lock().unwrap().is_none());
        exchange.commit_partitioned(17);
        assert!(slots
            .partitions
            .iter()
            .all(|part| part.lock().unwrap().is_none()));
        // Later rows must not block or replace the first validation error.
        // SAFETY: the previous commit has finished reading the slots.
        let (_, positive, sum_q) = unsafe { exchange.slot_mut(0) }.dense();
        positive[0] = 0;
        *sum_q.last_mut().unwrap() = 0;
        for epoch in 18..21 {
            for owner in 0..exchange.worker_count {
                exchange.reduce_partition(owner, epoch);
            }
            exchange.commit_partitioned(epoch);
        }
        assert_eq!(
            exchange.finish().unwrap_err(),
            "regional resistance row 17 positive count exceeds infected denominator"
        );
    }

    #[test]
    fn regional_fragment_write_zero_drains_later_rows_and_preserves_first_error() {
        struct ZeroAfterHeader {
            header_complete: bool,
            attempted: Option<Sender<()>>,
        }

        impl Write for ZeroAfterHeader {
            fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
                if !self.header_complete {
                    self.header_complete = buffer.contains(&b'\n');
                    return Ok(buffer.len());
                }
                assert!(!buffer.is_empty());
                self.attempted
                    .take()
                    .expect("writer retried after WriteZero")
                    .send(())
                    .unwrap();
                Ok(0)
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        // Bound both the blocking sends on the one-row queue and the writer join.
        let (done, result) = mpsc::channel();
        let producer = thread::spawn(move || {
            let (attempted, observed) = mpsc::channel();
            let exchange = RegionalResistanceExchange::new(3, 42, 62);
            exchange.enable_writer(
                ZeroAfterHeader {
                    header_complete: false,
                    attempted: Some(attempted),
                },
                1,
            );
            let slots = exchange.slots.get().unwrap();
            for epoch in 0..5 {
                // Force serial validation replay on row 2 with a zero denominator.
                // SAFETY: this thread owns the slots between commits.
                let (_, positive, _) = unsafe { exchange.slot_mut(0) }.dense();
                positive[0] = u64::from(epoch == 2);
                for (owner, part) in slots.partitions.iter().enumerate() {
                    exchange.reduce_partition(owner, epoch);
                    assert_eq!(part.lock().unwrap().is_none(), epoch == 2 && owner == 0);
                }
                exchange.commit_partitioned(epoch);
                assert!(slots
                    .partitions
                    .iter()
                    .all(|part| part.lock().unwrap().is_none()));
                if epoch == 0 {
                    observed.recv().unwrap();
                }
            }
            done.send(exchange.finish()).unwrap();
        });
        let outcome = result
            .recv_timeout(Duration::from_secs(10))
            .expect("regional producer or writer stalled or panicked");
        producer.join().unwrap();

        // The exchange exposes only the display text of the original I/O error.
        let mut full: &mut [u8] = &mut [];
        let expected = full.write_all(b"x").unwrap_err();
        assert_eq!(expected.kind(), io::ErrorKind::WriteZero);
        assert_eq!(outcome.unwrap_err(), expected.to_string());
    }

    #[test]
    fn regional_high_bits_can_sum_to_max_without_overflow() {
        let exchange = RegionalResistanceExchange::new(2, 42, 62);
        exchange.enable_writer(io::sink(), 1);
        for (worker, value) in [1 << 63, u64::MAX >> 1].into_iter().enumerate() {
            // SAFETY: the test owns both slots and commits synchronously.
            let (infected, positive, sum_q) = unsafe { exchange.slot_mut(worker) }.dense();
            infected[0] = value;
            positive[0] = value;
            sum_q[0] = value;
            positive[1] = 1;
            sum_q[1] = 100 + worker as u64;
        }
        exchange.commit(0);
        for owner in 0..exchange.worker_count {
            exchange.reduce_partition(owner, 1);
        }
        exchange.commit_partitioned(1);

        let mut expected = RegionalResistanceOutputStream::new(io::sink(), 1).unwrap();
        let mut infected = vec![0; exchange.infected_cells];
        let mut positive = vec![0; exchange.pair_cells];
        let mut sum_q = vec![0; exchange.pair_cells];
        infected[0] = u64::MAX;
        positive[..2].copy_from_slice(&[u64::MAX, 2]);
        sum_q[..2].copy_from_slice(&[u64::MAX, 201]);
        expected.write_row(0, &infected, &positive, &sum_q).unwrap();
        expected.write_row(1, &infected, &positive, &sum_q).unwrap();
        assert_eq!(
            exchange.finish().unwrap().unwrap(),
            expected.finish().unwrap()
        );
    }

    #[test]
    fn regional_overflows_follow_worker_and_pair_order_before_sending() {
        use std::panic::{catch_unwind, AssertUnwindSafe};

        let exchange = RegionalResistanceExchange::new(3, 42, 62);
        exchange.enable_writer(io::sink(), 1);
        let last = exchange.pair_cells - 1;
        // Start at MAX, then add one on the specified worker for each plane.
        for (infected_at, positive_at, sum_at, sum_pair, expected) in [
            (1, 1, 1, 0, "regional infected reduction overflow"),
            (2, 1, 1, 0, "regional sum reduction overflow"),
            (2, 1, 1, last, "regional positive reduction overflow"),
            (2, 1, 2, 0, "regional positive reduction overflow"),
            (2, 2, 1, last, "regional sum reduction overflow"),
        ] {
            for worker in 0..3 {
                // SAFETY: the test owns every slot and commits synchronously.
                let (infected, positive, sum_q) = unsafe { exchange.slot_mut(worker) }.dense();
                let value = |at: usize| match worker {
                    0 => u64::MAX,
                    _ => u64::from(worker == at),
                };
                *infected.last_mut().unwrap() = value(infected_at);
                positive[last] = value(positive_at);
                sum_q.fill(0);
                sum_q[sum_pair] = value(sum_at);
            }
            for partitioned in [false, true] {
                let panic = catch_unwind(AssertUnwindSafe(|| {
                    if partitioned {
                        for owner in (0..exchange.worker_count).rev() {
                            exchange.reduce_partition(owner, 0);
                        }
                        let slots = exchange.slots.get().unwrap();
                        assert!(slots.partitions[1].lock().unwrap().is_some());
                        assert!(slots.partitions[2].lock().unwrap().is_none());
                        exchange.commit_partitioned(0);
                    } else {
                        exchange.commit(0);
                    }
                }))
                .unwrap_err();
                let message = panic
                    .downcast_ref::<&str>()
                    .copied()
                    .or_else(|| panic.downcast_ref::<String>().map(String::as_str));
                assert_eq!(message, Some(expected));
            }
        }
        assert_eq!(exchange.finish().unwrap().unwrap().rows, 0);
    }

    #[test]
    fn scoped_death_storage_is_opt_in_bounded_and_deterministically_reduced() {
        let exchange = RegionalResistanceExchange::new(4, 42, 62);
        let path = output_path("scoped-deaths-bounded");
        let file = File::options()
            .write(true)
            .create_new(true)
            .open(&path)
            .unwrap();
        exchange
            .enable_scoped_deaths(
                file,
                ScopedDeathOutputIdentity::new(
                    "a".repeat(40),
                    "c".repeat(64),
                    "190001_repeat_3".to_owned(),
                    42,
                    3,
                )
                .unwrap(),
            )
            .unwrap();
        let expected_cells = 4 * SCOPED_DEATH_CELL_COUNT;
        assert_eq!(exchange.retained_scoped_death_u64_cells(), expected_cells);
        for epoch in 0..64 {
            exchange.record_scoped_death(3, 5, 4, 1);
            exchange.record_scoped_death(0, 0, 0, 0);
            exchange.commit(epoch);
            assert_eq!(exchange.retained_scoped_death_u64_cells(), expected_cells);
        }
        let attestation = exchange.finish_scoped_deaths().unwrap().unwrap();
        assert_eq!((attestation.rows, attestation.columns), (64, 93));
        let text = fs::read_to_string(&path).unwrap();
        assert_eq!(text.lines().count(), 65);
        let mut lines = text.lines();
        let header = lines.next().unwrap().split(',').collect::<Vec<_>>();
        let row = lines.next().unwrap().split(',').collect::<Vec<_>>();
        let value = |name: &str| row[header.iter().position(|field| *field == name).unwrap()];
        assert_eq!(value("scoped_deaths_sepsis_total"), "1");
        assert_eq!(value("scoped_deaths_infection_non_sepsis_total"), "1");
        assert_eq!(value("scoped_deaths_north_america_age_0_5_sepsis"), "1");
        assert_eq!(
            value("scoped_deaths_oceania_age_80plus_infection_non_sepsis"),
            "1"
        );
        fs::remove_file(path).unwrap();
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn writer_io_failure_is_returned_at_finish() {
        let exchange = RegionalResistanceExchange::new(1, 42, 62);
        exchange.enable(File::options().write(true).open("/dev/full").unwrap(), 1);
        assert!(exchange.finish().unwrap_err().contains("space"));
    }

    struct FailAfterHeader {
        header_complete: bool,
        failed: Arc<AtomicBool>,
    }

    impl Write for FailAfterHeader {
        fn write(&mut self, buffer: &[u8]) -> io::Result<usize> {
            if self.header_complete {
                self.failed.store(true, Ordering::Release);
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    "regional row write failure sentinel",
                ));
            }
            if buffer.contains(&b'\n') {
                self.header_complete = true;
            }
            Ok(buffer.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    #[test]
    fn row_write_failure_is_drained_and_returned_without_commit_panic() {
        let failed = Arc::new(AtomicBool::new(false));
        let exchange = RegionalResistanceExchange::new(1, 42, 62);
        exchange.enable_writer(
            FailAfterHeader {
                header_complete: false,
                failed: Arc::clone(&failed),
            },
            1,
        );
        exchange.commit(1);
        let deadline = Instant::now() + Duration::from_secs(2);
        while !failed.load(Ordering::Acquire) {
            assert!(Instant::now() < deadline, "writer failure was not observed");
            thread::yield_now();
        }
        exchange.commit(2);
        let error = exchange.finish().unwrap_err();
        assert!(error.contains("regional row write failure sentinel"));
    }

    #[test]
    fn scoped_death_write_failure_is_drained_joined_and_returned() {
        let failed = Arc::new(AtomicBool::new(false));
        let exchange = RegionalResistanceExchange::new(1, 42, 62);
        exchange
            .enable_scoped_deaths(
                FailAfterHeader {
                    header_complete: false,
                    failed: Arc::clone(&failed),
                },
                ScopedDeathOutputIdentity::new(
                    "a".repeat(40),
                    "b".repeat(64),
                    "123456".to_owned(),
                    1,
                    0,
                )
                .unwrap(),
            )
            .unwrap();
        exchange.record_scoped_death(0, 0, 0, 0);
        exchange.commit(1);
        let deadline = Instant::now() + Duration::from_secs(2);
        while !failed.load(Ordering::Acquire) {
            assert!(
                Instant::now() < deadline,
                "scoped writer failure was not observed"
            );
            thread::yield_now();
        }
        exchange.record_scoped_death(0, 1, 1, 1);
        exchange.commit(2);
        let error = exchange.finish_scoped_deaths().unwrap_err();
        assert!(error.contains("regional row write failure sentinel"));
    }

    #[test]
    fn scoped_death_counter_overflow_is_reported_without_panicking() {
        let exchange = RegionalResistanceExchange::new(1, 42, 62);
        exchange
            .enable_scoped_deaths(
                Vec::new(),
                ScopedDeathOutputIdentity::new(
                    "a".repeat(40),
                    "b".repeat(64),
                    "123456".to_owned(),
                    1,
                    0,
                )
                .unwrap(),
            )
            .unwrap();
        let slots = exchange.scoped_death_slots.get().unwrap();
        unsafe { *slots.cells[0].get() = u64::MAX };
        exchange.record_scoped_death(0, 0, 0, 0);
        exchange.commit(1);
        let error = exchange.finish_scoped_deaths().unwrap_err();
        assert!(error.contains("worker cell overflowed"));
    }
}

struct SummaryExchange {
    worker_count: usize,
    pair_count: usize,
    resistance_layout: DailyResistanceSummaryLayout,
    genotype_detail_layout: DailyGenotypeDetailSummaryLayout,
    persist_resistance_summary: bool,
    collect_contextual_resistance: bool,
    persist_contextual_resistance: bool,
    collect_genotype_detail: bool,
    persist_genotype_detail: bool,
    slot_sum: Vec<UnsafeCell<f64>>,
    slot_sum_q: Vec<UnsafeCell<u64>>,
    slot_positive: Vec<UnsafeCell<u64>>,
    slot_context_deltas: Vec<UnsafeCell<PublishedResistanceContextDeltas>>,
    slot_mechanism_deltas: Vec<UnsafeCell<PublishedMechanismDeltas>>,
    slot_positive_records: Vec<UnsafeCell<u64>>,
    slot_records: Vec<UnsafeCell<[u64; 2]>>,
    native_reduce: bool,
    global_sum: Vec<UnsafeCell<f64>>,
    global_sum_q: Vec<UnsafeCell<u64>>,
    global_positive: Vec<UnsafeCell<u64>>,
    // Keep an exact u16-grid numerator for each hospital-acquired pair. As in S67,
    // checked integer reduction gives the same total in any order and avoids negative
    // drift from floating-point cancellation.
    global_hospital_acquired_sum_q: Vec<UnsafeCell<u64>>,
    global_hospitalized_positive: Vec<UnsafeCell<u64>>,
    // S67 tracks exact u16-grid numerator stocks per pair. Reduce them with checked
    // integer arithmetic.
    global_hospitalized_sum_q: Vec<UnsafeCell<u64>>,
    global_mechanism_counts: Vec<UnsafeCell<u64>>,
    global_positive_records: Vec<UnsafeCell<u64>>,
    global_records: [AtomicU64; 2],
    resistance_log: UnsafeCell<DailyResistanceSummaryLog>,
    genotype_detail_log: UnsafeCell<DailyGenotypeDetailSummaryLog>,
    #[cfg(test)]
    published: EpochBarrier,
    #[cfg(test)]
    reduced: EpochBarrier,
}

// SAFETY: each worker publishes one slot and keeps it frozen through commit.
// Parallel reducers own disjoint ranges by worker ID or unique queue claim.
// The barrier or final queue increment orders their writes before log commit.
// In serial mode one claimant reduces and commits the entire row.
unsafe impl Sync for SummaryExchange {}

impl SummaryExchange {
    fn new(
        worker_count: usize,
        bacteria_count: usize,
        drug_count: usize,
        mechanism_count: usize,
        native_reduce: bool,
        persist_resistance_summary: bool,
        collect_contextual_resistance: bool,
        persist_contextual_resistance: bool,
        collect_genotype_detail: bool,
        persist_genotype_detail: bool,
    ) -> Self {
        assert!(!persist_contextual_resistance || collect_contextual_resistance);
        assert!(!persist_contextual_resistance || persist_resistance_summary);
        assert!(!persist_genotype_detail || collect_genotype_detail);
        let resistance_layout = DailyResistanceSummaryLayout::new(bacteria_count, drug_count);
        let genotype_detail_layout =
            DailyGenotypeDetailSummaryLayout::new(bacteria_count, drug_count, mechanism_count);
        let pair_count = resistance_layout.pair_count();
        let cell_count = pair_count * (2 + usize::from(collect_genotype_detail));
        let positive_record_cell_count =
            bacteria_count * (2 + usize::from(collect_genotype_detail));
        Self {
            worker_count,
            pair_count,
            resistance_layout,
            genotype_detail_layout,
            persist_resistance_summary,
            collect_contextual_resistance,
            persist_contextual_resistance,
            collect_genotype_detail,
            persist_genotype_detail,
            slot_sum: (0..worker_count * cell_count)
                .map(|_| UnsafeCell::new(0.0))
                .collect(),
            slot_sum_q: (0..worker_count * pair_count * 2)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            slot_positive: (0..worker_count * cell_count)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            slot_context_deltas: (0..worker_count)
                .map(|_| UnsafeCell::new(PublishedResistanceContextDeltas::new(worker_count)))
                .collect(),
            slot_mechanism_deltas: (0..worker_count)
                .map(|_| UnsafeCell::new(PublishedMechanismDeltas::new(worker_count)))
                .collect(),
            slot_positive_records: (0..worker_count * positive_record_cell_count)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            slot_records: (0..worker_count).map(|_| UnsafeCell::new([0; 2])).collect(),
            native_reduce: native_reduce && native_summary_reduce_available(),
            global_sum: (0..cell_count).map(|_| UnsafeCell::new(0.0)).collect(),
            global_sum_q: (0..pair_count * 2).map(|_| UnsafeCell::new(0)).collect(),
            global_positive: (0..cell_count).map(|_| UnsafeCell::new(0)).collect(),
            global_hospital_acquired_sum_q: (0..pair_count).map(|_| UnsafeCell::new(0)).collect(),
            global_hospitalized_positive: (0..pair_count).map(|_| UnsafeCell::new(0)).collect(),
            global_hospitalized_sum_q: (0..pair_count).map(|_| UnsafeCell::new(0)).collect(),
            global_mechanism_counts: (0..genotype_detail_layout.mechanism_cell_count())
                .map(|_| UnsafeCell::new(0))
                .collect(),
            global_positive_records: (0..positive_record_cell_count)
                .map(|_| UnsafeCell::new(0))
                .collect(),
            global_records: [AtomicU64::new(0), AtomicU64::new(0)],
            resistance_log: UnsafeCell::new(DailyResistanceSummaryLog::new(
                resistance_layout,
                persist_contextual_resistance,
            )),
            genotype_detail_log: UnsafeCell::new(DailyGenotypeDetailSummaryLog::new(
                genotype_detail_layout,
            )),
            #[cfg(test)]
            published: EpochBarrier::new(worker_count),
            #[cfg(test)]
            reduced: EpochBarrier::new(worker_count),
        }
    }

    fn prepare_log(&self, rows: usize) {
        if self.persist_resistance_summary {
            // Runtime::run is single-flight; workers cannot publish while the next log is reserved.
            let log = unsafe { &mut *self.resistance_log.get() };
            assert!(log.is_empty());
            log.reserve_rows(rows);
        }
        if self.persist_genotype_detail {
            let log = unsafe { &mut *self.genotype_detail_log.get() };
            assert!(log.is_empty());
            log.reserve_rows(rows);
        }
    }

    fn commit(&self, epoch: u64) {
        if self.persist_resistance_summary {
            let cell_count = self.resistance_layout.cell_count();
            // SAFETY: every global column completed before the sole log committer runs.
            let sums: Vec<f64> = (0..cell_count)
                .map(|cell| {
                    (unsafe { *self.global_sum_q[cell].get() }) as f64 / f64::from(u16::MAX)
                })
                .collect();
            let sums = sums.as_slice();
            let positive = unsafe {
                std::slice::from_raw_parts(self.global_positive.as_ptr().cast::<u64>(), cell_count)
            };
            let context_cell_count = if self.persist_contextual_resistance {
                self.pair_count
            } else {
                0
            };
            // The single f64 conversion boundary for the exact
            // hospital-acquired integer numerator stock: q / 65535.0, the
            // official v1 u16-grid reload. The maintained stock itself is
            // integer-exact, so this value is finite and nonnegative by
            // construction.
            let hospital_acquired_sums: Vec<f64> = (0..context_cell_count)
                .map(|pair| {
                    (unsafe { *self.global_hospital_acquired_sum_q[pair].get() }) as f64
                        / u16::MAX as f64
                })
                .collect();
            let hospital_acquired_sums = hospital_acquired_sums.as_slice();
            let hospitalized_positive = unsafe {
                std::slice::from_raw_parts(
                    self.global_hospitalized_positive.as_ptr().cast::<u64>(),
                    context_cell_count,
                )
            };
            // Retaining the base resistance summary requires the full width of S67
            // (`any_r_sum_by_bacteria_drug_hospital`), even when the optional contextual
            // outputs are disabled.
            let hospitalized_sum_q = unsafe {
                std::slice::from_raw_parts(
                    self.global_hospitalized_sum_q.as_ptr().cast::<u64>(),
                    self.pair_count,
                )
            };
            unsafe {
                (*self.resistance_log.get()).push(
                    epoch,
                    sums,
                    positive,
                    hospital_acquired_sums,
                    hospitalized_positive,
                    hospitalized_sum_q,
                );
            }
        }
        if self.persist_genotype_detail {
            let detail_start = self.pair_count * 2;
            let bacteria_count = self.genotype_detail_layout.bacteria_count();
            let microbiome_start = bacteria_count;
            let mic_sums = unsafe {
                std::slice::from_raw_parts(
                    self.global_sum.as_ptr().cast::<f64>().add(detail_start),
                    self.pair_count,
                )
            };
            let mic_lt2 = unsafe {
                std::slice::from_raw_parts(
                    self.global_positive
                        .as_ptr()
                        .cast::<u64>()
                        .add(detail_start),
                    self.pair_count,
                )
            };
            let mechanism_counts = unsafe {
                std::slice::from_raw_parts(
                    self.global_mechanism_counts.as_ptr().cast::<u64>(),
                    self.global_mechanism_counts.len(),
                )
            };
            let microbiome_resistant = unsafe {
                std::slice::from_raw_parts(
                    self.global_positive_records
                        .as_ptr()
                        .cast::<u64>()
                        .add(microbiome_start),
                    bacteria_count,
                )
            };
            let microbiome_majority = self.microbiome_majority_records_by_bacteria();
            unsafe {
                (*self.genotype_detail_log.get()).push(
                    epoch,
                    mic_sums,
                    mic_lt2,
                    mechanism_counts,
                    microbiome_resistant,
                    microbiome_majority,
                );
            }
        }
    }

    fn take_log(&self) -> DailyResistanceSummaryLog {
        // Every worker reply is received before extraction and no next run has been dispatched.
        unsafe {
            std::mem::replace(
                &mut *self.resistance_log.get(),
                DailyResistanceSummaryLog::new(
                    self.resistance_layout,
                    self.persist_contextual_resistance,
                ),
            )
        }
    }

    fn take_genotype_detail_log(&self) -> DailyGenotypeDetailSummaryLog {
        // Every worker reply is received before extraction and no next run has been dispatched.
        unsafe {
            std::mem::replace(
                &mut *self.genotype_detail_log.get(),
                DailyGenotypeDetailSummaryLog::new(self.genotype_detail_layout),
            )
        }
    }

    #[cfg(test)]
    fn collect(
        &self,
        worker_id: usize,
        infection: &ResistanceGenotypeSummary,
        microbiome: &ResistanceGenotypeSummary,
    ) -> (u64, Option<u64>) {
        self.publish(worker_id, infection, microbiome);
        self.published.wait_with_last(worker_id, || {});
        let reduced_cells = self.reduce(worker_id);
        let mut checksum = 0u64;
        let was_last = self.reduced.wait_with_last(worker_id, || {
            checksum = self.global_checksum();
        });
        (reduced_cells, was_last.then_some(checksum))
    }

    fn publish(
        &self,
        worker_id: usize,
        infection: &ResistanceGenotypeSummary,
        microbiome: &ResistanceGenotypeSummary,
    ) {
        assert!(worker_id < self.worker_count);
        assert_eq!(infection.sum_by_pair.len(), self.pair_count);
        assert_eq!(microbiome.sum_by_pair.len(), self.pair_count);
        let bacteria_count = self.resistance_layout.bacteria_count();
        assert_eq!(infection.positive_records_by_bacteria.len(), bacteria_count);
        assert_eq!(
            microbiome.positive_records_by_bacteria.len(),
            bacteria_count
        );
        assert_eq!(infection.collects_detail(), self.collect_genotype_detail);
        assert_eq!(microbiome.collects_detail(), self.collect_genotype_detail);
        let cell_count = self.global_sum.len();
        let row_start = worker_id * cell_count;
        // SAFETY: only `worker_id` writes its flat row, and readers wait at `published`.
        let sum = unsafe {
            std::slice::from_raw_parts_mut(
                self.slot_sum.as_ptr().cast::<f64>().add(row_start) as *mut f64,
                cell_count,
            )
        };
        let positive = unsafe {
            std::slice::from_raw_parts_mut(
                self.slot_positive.as_ptr().cast::<u64>().add(row_start) as *mut u64,
                cell_count,
            )
        };
        sum[..self.pair_count].copy_from_slice(&infection.sum_by_pair);
        sum[self.pair_count..self.pair_count * 2].copy_from_slice(&microbiome.sum_by_pair);
        positive[..self.pair_count].copy_from_slice(&infection.positive_by_pair);
        positive[self.pair_count..self.pair_count * 2]
            .copy_from_slice(&microbiome.positive_by_pair);
        let q_start = worker_id * self.pair_count * 2;
        for pair in 0..self.pair_count {
            // SAFETY: owner-only slot, read only beyond the publication barrier.
            unsafe {
                *self.slot_sum_q[q_start + pair].get() = infection.sum_q_by_pair[pair];
                *self.slot_sum_q[q_start + self.pair_count + pair].get() =
                    microbiome.sum_q_by_pair[pair];
            }
        }
        if self.collect_genotype_detail {
            sum[self.pair_count * 2..].copy_from_slice(&infection.mic_sum_by_pair);
            positive[self.pair_count * 2..].copy_from_slice(&infection.mic_lt2_by_pair);
            unsafe {
                (&mut *self.slot_mechanism_deltas[worker_id].get()).publish(
                    &infection.mechanism_deltas,
                    self.worker_count,
                    self.genotype_detail_layout.mechanism_cell_count(),
                );
            }
        } else {
            debug_assert!(infection.mechanism_deltas.is_empty());
        }
        // Publish and reduce the sparse context data when the optional contextual planes
        // or the required S67 plane need it. S67 follows the base resistance summary.
        let needs_context_envelope =
            self.collect_contextual_resistance || self.persist_resistance_summary;
        if needs_context_envelope {
            unsafe {
                (&mut *self.slot_context_deltas[worker_id].get()).publish(
                    &infection.context_deltas,
                    self.worker_count,
                    self.pair_count,
                );
            }
        } else {
            debug_assert!(infection.context_deltas.is_empty());
        }
        let positive_record_cell_count = self.global_positive_records.len();
        let record_row_start = worker_id * positive_record_cell_count;
        let positive_records = unsafe {
            std::slice::from_raw_parts_mut(
                self.slot_positive_records
                    .as_ptr()
                    .cast::<u64>()
                    .add(record_row_start) as *mut u64,
                positive_record_cell_count,
            )
        };
        positive_records[..bacteria_count].copy_from_slice(&infection.positive_records_by_bacteria);
        positive_records[bacteria_count..bacteria_count * 2]
            .copy_from_slice(&microbiome.positive_records_by_bacteria);
        if self.collect_genotype_detail {
            positive_records[bacteria_count * 2..]
                .copy_from_slice(&microbiome.majority_records_by_bacteria);
        }
        unsafe {
            *self.slot_records[worker_id].get() = [infection.records, microbiome.records];
        }
    }

    fn cell_range(&self, owner: usize) -> std::ops::Range<usize> {
        let cells = self.global_sum.len();
        cells * owner / self.worker_count..cells * (owner + 1) / self.worker_count
    }

    fn reduce(&self, owner: usize) -> u64 {
        let q_cells = self.global_sum_q.len();
        self.reduce_grid_sum_range(
            q_cells * owner / self.worker_count,
            q_cells * (owner + 1) / self.worker_count,
        );
        let cell_count = self.global_sum.len();
        let std::ops::Range { start, end } = self.cell_range(owner);
        if self.native_reduce {
            native_summary_reduce(
                &self.slot_sum,
                &self.slot_positive,
                self.worker_count,
                cell_count,
                start,
                end,
                &self.global_sum,
                &self.global_positive,
            );
        } else {
            for cell in start..end {
                let mut sum = 0.0f64;
                let mut positive = 0u64;
                for worker in 0..self.worker_count {
                    let index = worker * cell_count + cell;
                    // SAFETY: published slots stay frozen through commit.
                    sum += unsafe { *self.slot_sum[index].get() };
                    positive = positive.wrapping_add(unsafe { *self.slot_positive[index].get() });
                }
                // SAFETY: only this owner writes cells in start..end.
                unsafe {
                    *self.global_sum[cell].get() = sum;
                    *self.global_positive[cell].get() = positive;
                }
            }
        }
        if owner == 0 {
            for compartment in 0..2 {
                let records = self.slot_records.iter().fold(0u64, |records, slot| {
                    // SAFETY: published slots stay frozen through commit.
                    records.wrapping_add(unsafe { (&*slot.get())[compartment] })
                });
                self.global_records[compartment].store(records, Ordering::Relaxed);
            }
        }
        if self.collect_contextual_resistance || self.persist_resistance_summary {
            self.reduce_infection_context_deltas(owner);
        }
        if self.collect_genotype_detail {
            self.reduce_mechanism_deltas(owner);
        }
        let positive_record_cell_count = self.global_positive_records.len();
        let positive_record_start = positive_record_cell_count * owner / self.worker_count;
        let positive_record_end = positive_record_cell_count * (owner + 1) / self.worker_count;
        self.reduce_positive_record_range(positive_record_start, positive_record_end);
        ((end - start) * self.worker_count) as u64
    }

    fn reduce_all(&self) -> u64 {
        self.reduce_grid_sum_range(0, self.global_sum_q.len());
        let cell_count = self.global_sum.len();
        if self.native_reduce {
            native_summary_reduce(
                &self.slot_sum,
                &self.slot_positive,
                self.worker_count,
                cell_count,
                0,
                cell_count,
                &self.global_sum,
                &self.global_positive,
            );
        } else {
            for cell in 0..cell_count {
                let mut sum = 0.0f64;
                let mut positive = 0u64;
                for worker in 0..self.worker_count {
                    let index = worker * cell_count + cell;
                    // SAFETY: every row was published before the coordinator released this
                    // generation, and only the serial claimant executes this reduction.
                    sum += unsafe { *self.slot_sum[index].get() };
                    positive = positive.wrapping_add(unsafe { *self.slot_positive[index].get() });
                }
                // SAFETY: the serial claimant is the sole global-cell writer.
                unsafe {
                    *self.global_sum[cell].get() = sum;
                    *self.global_positive[cell].get() = positive;
                }
            }
        }
        for compartment in 0..2 {
            let records = self.slot_records.iter().fold(0u64, |records, slot| {
                // SAFETY: every row was published before this sole reducer was released.
                records.wrapping_add(unsafe { (&*slot.get())[compartment] })
            });
            self.global_records[compartment].store(records, Ordering::Relaxed);
        }
        if self.collect_contextual_resistance || self.persist_resistance_summary {
            self.reduce_all_infection_context_deltas();
        }
        if self.collect_genotype_detail {
            self.reduce_all_mechanism_deltas();
        }
        self.reduce_positive_record_range(0, self.global_positive_records.len());
        (cell_count * self.worker_count) as u64
    }

    fn reduce_positive_record_range(&self, start: usize, end: usize) {
        let cell_count = self.global_positive_records.len();
        for cell in start..end {
            let mut positive = 0u64;
            for worker in 0..self.worker_count {
                positive = positive.wrapping_add(unsafe {
                    *self.slot_positive_records[worker * cell_count + cell].get()
                });
            }
            unsafe {
                *self.global_positive_records[cell].get() = positive;
            }
        }
    }

    fn reduce_grid_sum_range(&self, start: usize, end: usize) {
        let cells = self.global_sum_q.len();
        for cell in start..end {
            let mut sum = 0u64;
            for worker in 0..self.worker_count {
                // SAFETY: all owners published, and reducer ranges are disjoint.
                sum = sum
                    .checked_add(unsafe { *self.slot_sum_q[worker * cells + cell].get() })
                    .expect("stored-grid summary numerator overflow");
            }
            unsafe {
                *self.global_sum_q[cell].get() = sum;
            }
        }
    }

    fn reduce_infection_context_deltas(&self, owner: usize) {
        let start_pair = self.pair_count * owner / self.worker_count;
        let end_pair = self.pair_count * (owner + 1) / self.worker_count;
        for publisher in 0..self.worker_count {
            let slot = unsafe { &*self.slot_context_deltas[publisher].get() };
            for delta in &slot.entries[slot.owner_offsets[owner]..slot.owner_offsets[owner + 1]] {
                debug_assert!((start_pair..end_pair).contains(&(delta.pair as usize)));
                self.apply_infection_context_delta(*delta);
            }
        }
    }

    fn reduce_all_infection_context_deltas(&self) {
        for publisher in 0..self.worker_count {
            let slot = unsafe { &*self.slot_context_deltas[publisher].get() };
            for &delta in &slot.entries {
                self.apply_infection_context_delta(delta);
            }
        }
    }

    fn apply_infection_context_delta(&self, delta: ResistanceContextDelta) {
        let pair = delta.pair as usize;
        debug_assert!(pair < self.pair_count);
        unsafe {
            // As in S67, underflow in this integer sum signals an imbalance in the
            // updates and must fail. Floating-point rounding cannot account for it.
            let current_hospital_acquired_q = *self.global_hospital_acquired_sum_q[pair].get();
            *self.global_hospital_acquired_sum_q[pair].get() = if delta.hospital_acquired_sum_q >= 0
            {
                current_hospital_acquired_q
                    .checked_add(delta.hospital_acquired_sum_q as u64)
                    .expect("v3 global hospital-acquired numerator stock overflow")
            } else {
                current_hospital_acquired_q
                    .checked_sub(delta.hospital_acquired_sum_q.unsigned_abs())
                    .expect("v3 global hospital-acquired numerator stock underflow")
            };
            // Keep S67 exact across workers.
            let current_q = *self.global_hospitalized_sum_q[pair].get();
            *self.global_hospitalized_sum_q[pair].get() = if delta.hospitalized_sum_q >= 0 {
                current_q
                    .checked_add(delta.hospitalized_sum_q as u64)
                    .expect("v3 global S67 numerator stock overflow")
            } else {
                current_q
                    .checked_sub(delta.hospitalized_sum_q.unsigned_abs())
                    .expect("v3 global S67 numerator stock underflow")
            };
            let current = *self.global_hospitalized_positive[pair].get();
            *self.global_hospitalized_positive[pair].get() = if delta.hospitalized_positive >= 0 {
                current
                    .checked_add(delta.hospitalized_positive as u64)
                    .expect("v3 global hospitalized resistance stock overflow")
            } else {
                current
                    .checked_sub(delta.hospitalized_positive.unsigned_abs())
                    .expect("v3 global hospitalized resistance stock underflow")
            };
        }
    }

    fn reduce_mechanism_deltas(&self, owner: usize) {
        let cell_count = self.global_mechanism_counts.len();
        let start_cell = cell_count * owner / self.worker_count;
        let end_cell = cell_count * (owner + 1) / self.worker_count;
        for publisher in 0..self.worker_count {
            let slot = unsafe { &*self.slot_mechanism_deltas[publisher].get() };
            for &delta in &slot.entries[slot.owner_offsets[owner]..slot.owner_offsets[owner + 1]] {
                debug_assert!((start_cell..end_cell).contains(&(delta.cell as usize)));
                self.apply_mechanism_delta(delta);
            }
        }
    }

    fn reduce_all_mechanism_deltas(&self) {
        for publisher in 0..self.worker_count {
            let slot = unsafe { &*self.slot_mechanism_deltas[publisher].get() };
            for &delta in &slot.entries {
                self.apply_mechanism_delta(delta);
            }
        }
    }

    fn apply_mechanism_delta(&self, delta: MechanismCountDelta) {
        let cell = delta.cell as usize;
        debug_assert!(cell < self.global_mechanism_counts.len());
        unsafe {
            let current = *self.global_mechanism_counts[cell].get();
            *self.global_mechanism_counts[cell].get() = if delta.change >= 0 {
                current
                    .checked_add(delta.change as u64)
                    .expect("v3 global infection mechanism stock overflow")
            } else {
                current
                    .checked_sub(delta.change.unsigned_abs())
                    .expect("v3 global infection mechanism stock underflow")
            };
        }
    }

    #[cfg(test)]
    fn positive_records_by_bacteria(&self, compartment: ResistanceCompartment) -> &[u64] {
        let bacteria_count = self.resistance_layout.bacteria_count();
        let start = match compartment {
            ResistanceCompartment::Infection => 0,
            ResistanceCompartment::Microbiome => bacteria_count,
        };
        unsafe {
            std::slice::from_raw_parts(
                self.global_positive_records
                    .as_ptr()
                    .cast::<u64>()
                    .add(start),
                bacteria_count,
            )
        }
    }

    fn microbiome_majority_records_by_bacteria(&self) -> &[u64] {
        assert!(self.collect_genotype_detail);
        let bacteria_count = self.resistance_layout.bacteria_count();
        unsafe {
            std::slice::from_raw_parts(
                self.global_positive_records
                    .as_ptr()
                    .cast::<u64>()
                    .add(bacteria_count * 2),
                bacteria_count,
            )
        }
    }

    fn global_checksum(&self) -> u64 {
        let mut checksum = self.global_records[0].load(Ordering::Relaxed)
            ^ self.global_records[1]
                .load(Ordering::Relaxed)
                .rotate_left(17);
        // Output-only detail planes must not perturb the canonical model checksum.
        for cell in 0..self.resistance_layout.cell_count() {
            // SAFETY: the barrier or the acquire of all summary commits
            // establishes completion of every reducer before this read.
            let sum = unsafe { *self.global_sum[cell].get() };
            let positive = unsafe { *self.global_positive[cell].get() };
            checksum =
                checksum.rotate_left(7) ^ sum.to_bits() ^ positive.rotate_left((cell % 63) as u32);
        }
        checksum
    }
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
extern "C" {
    fn amr_v3_reduce_genotype_summaries_avx512(
        slot_sum: *const f64,
        slot_positive: *const u64,
        worker_count: usize,
        cell_count: usize,
        start: usize,
        end: usize,
        global_sum: *mut f64,
        global_positive: *mut u64,
    );
}

#[inline]
fn native_summary_reduce_available() -> bool {
    cfg!(all(feature = "native-c-kernels", target_arch = "x86_64"))
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
fn native_summary_reduce(
    slot_sum: &[UnsafeCell<f64>],
    slot_positive: &[UnsafeCell<u64>],
    worker_count: usize,
    cell_count: usize,
    start: usize,
    end: usize,
    global_sum: &[UnsafeCell<f64>],
    global_positive: &[UnsafeCell<u64>],
) {
    // SAFETY: the exchange freezes all input rows and gives this caller a
    // disjoint output range. The native kernel does not access outside these arrays.
    unsafe {
        amr_v3_reduce_genotype_summaries_avx512(
            slot_sum.as_ptr().cast::<f64>(),
            slot_positive.as_ptr().cast::<u64>(),
            worker_count,
            cell_count,
            start,
            end,
            global_sum.as_ptr().cast::<f64>() as *mut f64,
            global_positive.as_ptr().cast::<u64>() as *mut u64,
        );
    }
}

#[cfg(not(all(feature = "native-c-kernels", target_arch = "x86_64")))]
fn native_summary_reduce(
    _slot_sum: &[UnsafeCell<f64>],
    _slot_positive: &[UnsafeCell<u64>],
    _worker_count: usize,
    _cell_count: usize,
    _start: usize,
    _end: usize,
    _global_sum: &[UnsafeCell<f64>],
    _global_positive: &[UnsafeCell<u64>],
) {
    unreachable!("native v3 summary reduction is unavailable on this build")
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
unsafe extern "C" {
    fn amr_v3_reconcile_infection_carriage_avx512(
        persons: *const u32,
        clinical_flags: *mut u8,
        levels: *const f64,
        len: usize,
        bacteria_masks_by_person: *const u64,
        bacteria_bit: u64,
        eps: f64,
        deltas_out: *mut i64,
    );
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
#[inline]
fn native_reconcile_infection_carriage(
    persons: &[u32],
    clinical_flags: &mut [u8],
    levels: &[f64],
    bacteria_masks_by_person: &[u64],
    bacteria_bit: u64,
) -> [i64; 2] {
    assert_eq!(persons.len(), clinical_flags.len());
    assert_eq!(persons.len(), levels.len());
    let mut deltas = [0i64; 2];
    unsafe {
        amr_v3_reconcile_infection_carriage_avx512(
            persons.as_ptr(),
            clinical_flags.as_mut_ptr(),
            levels.as_ptr(),
            persons.len(),
            bacteria_masks_by_person.as_ptr(),
            bacteria_bit,
            INFECTION_EPS,
            deltas.as_mut_ptr(),
        );
    }
    deltas
}

#[cfg(not(all(feature = "native-c-kernels", target_arch = "x86_64")))]
fn native_reconcile_infection_carriage(
    _persons: &[u32],
    _clinical_flags: &mut [u8],
    _levels: &[f64],
    _bacteria_masks_by_person: &[u64],
    _bacteria_bit: u64,
) -> [i64; 2] {
    unreachable!("native carrier reconciliation is unavailable on this build")
}

/// Tests select one of the three exchange schedules through
/// `GenotypeEpochRuntime::new_with_exchange_mode_for_test` without changing the process
/// environment. Production passes `None` and reads `AMR_V3_EPOCH_EXCHANGE_LOOKAHEAD` and
/// `AMR_V3_PIPELINED_PARTITIONED_SUMMARY`, both of which default to `true`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ExchangeModeOverride {
    pub lookahead: bool,
    pub partitioned_summary: bool,
    /// Tests can move the annual ratchet update ahead of acquisition and skip its normal
    /// commit to check sensitivity to phase order. The accessor always returns `false`
    /// outside tests.
    #[cfg(test)]
    pub ratchet_writer_moved_for_test: bool,
}

impl ExchangeModeOverride {
    fn from_environment() -> Self {
        let enabled = |name: &str| {
            std::env::var(name)
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true)
        };
        Self {
            lookahead: enabled("AMR_V3_EPOCH_EXCHANGE_LOOKAHEAD"),
            partitioned_summary: enabled("AMR_V3_PIPELINED_PARTITIONED_SUMMARY"),
            #[cfg(test)]
            ratchet_writer_moved_for_test: false,
        }
    }
}

pub struct GenotypeEpochRuntime {
    people: usize,
    workers: Vec<WorkerHandle>,
    summary_exchange: Arc<SummaryExchange>,
    daily_summary_exchange: Arc<DailySummaryExchange>,
    regional_resistance_exchange: Arc<RegionalResistanceExchange>,
    #[cfg(feature = "v3-b17-mode-observer")]
    b17_mode_observer: Arc<B17ModeObserverExchange>,
    /// Set from the start of dispatch until every reply passes validation. A panic during
    /// that interval leaves the transaction open. Later calls to `run` must reject the
    /// runtime because the previous generation may still be in flight. Drop it and
    /// construct a new one.
    epoch_txn_open: bool,
    /// Worker exit guards and failed dispatches or replies set this flag so surviving
    /// workers can leave coordination waits. `Drop` also sets it before joining workers.
    fault: FaultSignal,
    /// Maximum normalized `drug_evaluation_days` across all compiled treatment bundles,
    /// including NUMA copies. Cache this value at construction so `run` can check the
    /// scheduling horizon before dispatch. It is zero when neither `acquisition_events`
    /// nor `steady_state_clearance_replacement` can schedule an evaluation.
    post_infection_horizon_days: u32,
    initialization_census: Option<Box<CurrentDemographyInitializationCensus>>,
    comparison_identity: Option<Box<V3MatchedBaselineComparisonIdentity>>,
    #[cfg(test)]
    profile_exchange: Arc<crate::engine_v3::profile_reservoir::ProfileReservoirExchange>,
}

/// Keep the workers alive through output finalization and telemetry. The
/// full-horizon caller can release them, but cannot dispatch another epoch.
pub(super) struct CompletedEpochRuntime(GenotypeEpochRuntime);

impl CompletedEpochRuntime {
    pub(super) fn finish_regional_resistance_output(
        &mut self,
    ) -> Result<Option<RegionalResistanceOutputAttestation>, String> {
        self.0.finish_regional_resistance_output()
    }

    pub(super) fn finish_scoped_death_output(
        &mut self,
    ) -> Result<Option<ScopedDeathOutputAttestation>, String> {
        self.0.finish_scoped_death_output()
    }
}

struct CompiledScientificPrograms {
    program: Arc<V3ScientificProgram>,
    acquisition: Arc<AcquisitionProgram>,
    acquisition_envelopes: Arc<AcquisitionEnvelopeTable>,
    syndrome: Arc<SyndromeAcquisitionProgram>,
    clinical: Arc<ClinicalProgressionProgram>,
    testing: Arc<TestingProgram>,
    care: Arc<CareProgram>,
    treatment: Arc<TreatmentProgram>,
    resistance: Arc<ResistanceDynamicsProgram>,
    mortality: Arc<MortalityProgram>,
    lifecycle: Arc<LifecycleProgram>,
    demography: Arc<DemographyProgram>,
}

impl CompiledScientificPrograms {
    fn compiled_identity(
        &self,
        source_identity_sha256: [u8; 32],
    ) -> crate::engine_v3::compiled_identity::CompiledScientificProgramDigestTree {
        let mut classification =
            crate::engine_v3::compiled_identity::CanonicalComponentBuilder::new();
        classification.strings(
            "semantic_component[component]",
            &[
                "acquisition",
                "clinical_progression",
                "core_science",
                "demography",
                "diagnostic_testing",
                "mortality",
                "person_lifecycle",
                "resistance_dynamics",
                "supportive_care",
                "syndrome_acquisition",
                "treatment",
            ],
        );
        classification.strings(
            "excluded_replaceable_mechanics[classification]",
            &[
                "acquisition_envelope_table:candidate_generation_cache",
                "resistance_hgt_envelope_paths:candidate_generation_cache",
                "resistance_hgt_geometric_sampler:inverse_cdf_lookup_cache",
                "core_science_fingerprint:legacy_noncryptographic_cache_key",
                "transposed_or_widened_duplicate_columns:asserted_equal_to_logical_value",
            ],
        );
        let leaves = vec![
            classification.finish("identity_contract"),
            self.program.compiled_identity(),
            self.acquisition.compiled_identity(),
            self.syndrome.compiled_identity(),
            self.clinical.compiled_identity(),
            self.testing.compiled_identity(),
            self.care.compiled_identity(),
            self.treatment.compiled_identity(),
            self.resistance.compiled_identity(),
            self.mortality.compiled_identity(),
            self.lifecycle.compiled_identity(),
            self.demography.compiled_identity(),
        ];
        crate::engine_v3::compiled_identity::CompiledScientificProgramDigestTree::new(
            source_identity_sha256,
            leaves,
        )
    }

    fn from_program(
        program: Arc<V3ScientificProgram>,
        maximum_worker_people: usize,
        acquisition_disruption_tier_width: f64,
        acquisition_disruption_tier_count: usize,
    ) -> Self {
        Self::from_program_with_acquisition(
            program,
            maximum_worker_people,
            acquisition_disruption_tier_width,
            acquisition_disruption_tier_count,
            Arc::new(AcquisitionProgram::from_default_store()),
        )
    }

    /// Build the program stack from an explicitly compiled acquisition program. Every
    /// acquisition path and the profile exchange derive their typed persistence
    /// parameters from it, so an input override reaches all consumers.
    fn from_program_with_acquisition(
        program: Arc<V3ScientificProgram>,
        maximum_worker_people: usize,
        acquisition_disruption_tier_width: f64,
        acquisition_disruption_tier_count: usize,
        acquisition: Arc<AcquisitionProgram>,
    ) -> Self {
        Self::from_program_and_store_with_acquisition(
            program,
            crate::config::parameter_store(),
            maximum_worker_people,
            acquisition_disruption_tier_width,
            acquisition_disruption_tier_count,
            acquisition,
        )
    }

    fn from_program_and_store_with_acquisition(
        program: Arc<V3ScientificProgram>,
        store: &crate::config::ParameterStore,
        maximum_worker_people: usize,
        acquisition_disruption_tier_width: f64,
        acquisition_disruption_tier_count: usize,
        acquisition: Arc<AcquisitionProgram>,
    ) -> Self {
        let acquisition_envelopes = Arc::new(AcquisitionEnvelopeTable::new(
            &acquisition,
            acquisition_disruption_tier_width,
            acquisition_disruption_tier_count,
        ));
        let mut resistance = ResistanceDynamicsProgram::from_store(store, &program, 1.0);
        resistance.prepare_hgt_geometric_sampler(maximum_worker_people);
        Self {
            program,
            acquisition,
            acquisition_envelopes,
            syndrome: Arc::new(SyndromeAcquisitionProgram::from_current_science()),
            clinical: Arc::new(ClinicalProgressionProgram::from_store(store)),
            testing: Arc::new(TestingProgram::from_store(store)),
            care: Arc::new(CareProgram::from_store(store)),
            treatment: Arc::new(TreatmentProgram::from_store(store)),
            resistance: Arc::new(resistance),
            mortality: Arc::new(MortalityProgram::from_store(store)),
            lifecycle: Arc::new(LifecycleProgram::from_store(store)),
            demography: Arc::new(DemographyProgram::from_store(store)),
        }
    }

    fn from_store(
        store: &crate::config::ParameterStore,
        maximum_worker_people: usize,
        acquisition_disruption_tier_width: f64,
        acquisition_disruption_tier_count: usize,
    ) -> Self {
        Self::from_program_and_store_with_acquisition(
            Arc::new(V3ScientificProgram::from_parameter_store(store)),
            store,
            maximum_worker_people,
            acquisition_disruption_tier_width,
            acquisition_disruption_tier_count,
            Arc::new(AcquisitionProgram::from_store(store)),
        )
    }

    fn from_default_store(
        maximum_worker_people: usize,
        acquisition_disruption_tier_width: f64,
        acquisition_disruption_tier_count: usize,
    ) -> Self {
        Self::from_store(
            crate::config::matched_baseline_inputs(),
            maximum_worker_people,
            acquisition_disruption_tier_width,
            acquisition_disruption_tier_count,
        )
    }
}

/// Construct the matched-baseline compiled scientific stack and return its
/// canonical semantic digest tree without initializing or executing a model.
pub fn matched_baseline_compiled_scientific_program_digest_tree(
) -> crate::engine_v3::compiled_identity::CompiledScientificProgramDigestTree {
    let store = crate::config::matched_baseline_inputs();
    CompiledScientificPrograms::from_store(store, 1, 0.5, 1)
        .compiled_identity(store.matched_baseline_identity_sha256())
}

fn numa_local_programs_enabled() -> bool {
    std::env::var("AMR_V3_NUMA_LOCAL_PROGRAMS")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn build_numa_local_programs(
    worker_cpu_ids: &[usize],
    maximum_worker_people: usize,
    acquisition_disruption_tier_width: f64,
    acquisition_disruption_tier_count: usize,
    source_store: Option<&crate::config::ParameterStore>,
) -> Option<Vec<(usize, CompiledScientificPrograms)>> {
    let mut representatives = Vec::<(usize, usize)>::new();
    for &cpu in worker_cpu_ids {
        let node = numa_node_for_cpu(cpu)?;
        if representatives.iter().all(|&(seen, _)| seen != node) {
            representatives.push((node, cpu));
        }
    }
    thread::scope(|scope| {
        let mut programs = Vec::with_capacity(representatives.len());
        for (node, cpu) in representatives {
            let builder = thread::Builder::new()
                .name(format!("amr-v3-program-node-{node}"))
                .spawn_scoped(scope, move || {
                    let affinity = pin_current_thread(cpu);
                    let programs = match source_store {
                        Some(store) => CompiledScientificPrograms::from_store(
                            store,
                            maximum_worker_people,
                            acquisition_disruption_tier_width,
                            acquisition_disruption_tier_count,
                        ),
                        None => CompiledScientificPrograms::from_default_store(
                            maximum_worker_people,
                            acquisition_disruption_tier_width,
                            acquisition_disruption_tier_count,
                        ),
                    };
                    (affinity.pinned, programs)
                })
                .ok()?;
            let (pinned, bundle) = builder.join().ok()?;
            if !pinned {
                return None;
            }
            programs.push((node, bundle));
        }
        Some(programs)
    })
}

impl GenotypeEpochRuntime {
    pub fn enable_regional_resistance_output(&mut self, file: File, run_id: u32) {
        assert!(
            !self.epoch_txn_open,
            "cannot enable regional output during a run"
        );
        self.regional_resistance_exchange.enable(file, run_id);
    }

    pub fn finish_regional_resistance_output(
        &mut self,
    ) -> Result<Option<RegionalResistanceOutputAttestation>, String> {
        assert!(
            !self.epoch_txn_open,
            "cannot finish regional output during a run"
        );
        self.regional_resistance_exchange.finish()
    }

    pub fn enable_scoped_death_output(
        &mut self,
        file: File,
        identity: ScopedDeathOutputIdentity,
    ) -> Result<(), String> {
        if self.epoch_txn_open {
            return Err("cannot enable scoped-death output during a run".to_owned());
        }
        self.regional_resistance_exchange
            .enable_scoped_deaths(file, identity)
    }

    pub fn finish_scoped_death_output(
        &mut self,
    ) -> Result<Option<ScopedDeathOutputAttestation>, String> {
        if self.epoch_txn_open {
            return Err("cannot finish scoped-death output during a run".to_owned());
        }
        self.regional_resistance_exchange.finish_scoped_deaths()
    }

    pub fn new(mut config: GenotypeEpochRuntimeConfig) -> Self {
        config.normalize();
        Self::new_with_program_mode(
            config,
            Arc::new(V3ScientificProgram::from_default_store()),
            true,
            None,
        )
    }

    /// Enables the feature-gated read-only observer for the next and later
    /// runs on this runtime. Ordinary feature-enabled controls leave it off.
    #[cfg(feature = "v3-b17-mode-observer")]
    pub(crate) fn enable_b17_mode_observer(&mut self) {
        assert!(!self.epoch_txn_open, "cannot enable observer during a run");
        self.b17_mode_observer.enable();
    }

    /// Builds every compiled scientific subsystem from one validated matched-
    /// baseline input artifact. The supplied store is consumed only during
    /// construction; worker hot paths retain the resulting immutable programs.
    pub fn new_with_matched_baseline_inputs(
        mut config: GenotypeEpochRuntimeConfig,
        inputs: &crate::config::MatchedBaselineInputs,
    ) -> Self {
        config.normalize();
        Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_parameter_store(inputs)),
            false,
            None,
            None,
            Some(inputs),
            false,
            false,
            false,
        )
    }

    /// Require all seven Full-output source families when constructing the
    /// matched-baseline runtime. This path skips the initialization census and comparison
    /// identity.
    pub fn new_with_matched_baseline_full_output(
        mut config: GenotypeEpochRuntimeConfig,
        inputs: &crate::config::MatchedBaselineInputs,
    ) -> Self {
        config.normalize();
        Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_parameter_store(inputs)),
            false,
            None,
            None,
            Some(inputs),
            false,
            false,
            true,
        )
    }

    /// Construct `CurrentDemography` shards from one matched input artifact. Scan the
    /// initialized state once to bind the partition-independent identity to the compiled
    /// program and the required v1 Full output. Ordinary constructors skip this scan.
    pub fn new_with_matched_baseline_initialization_observation(
        mut config: GenotypeEpochRuntimeConfig,
        inputs: &crate::config::MatchedBaselineInputs,
    ) -> (
        Self,
        CurrentDemographyInitializationCensus,
        V3MatchedBaselineComparisonIdentity,
    ) {
        assert!(
            config.people != 0,
            "matched initialization observation requires a positive population"
        );
        let seed = match config.initialization {
            GenotypeEpochInitialization::CurrentDemography { seed } => seed,
            GenotypeEpochInitialization::SyntheticStress => {
                panic!("matched initialization observation is defined only for CurrentDemography")
            }
        };
        config.normalize();
        let mut runtime = Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_parameter_store(inputs)),
            false,
            None,
            None,
            Some(inputs),
            true,
            true,
            true,
        );
        let census = *runtime
            .initialization_census
            .take()
            .expect("matched initialization census was not returned by every worker");
        assert_eq!(census.seed, seed);
        let identity = *runtime
            .comparison_identity
            .take()
            .expect("matched initialization identity was not returned by every worker");
        (runtime, census, identity)
    }

    /// Construct the persistent shards and return the runtime with a read-only census
    /// taken before the first run. Ordinary construction skips the census scan.
    pub fn new_with_initialization_census(
        mut config: GenotypeEpochRuntimeConfig,
    ) -> (Self, CurrentDemographyInitializationCensus) {
        let seed = match config.initialization {
            GenotypeEpochInitialization::CurrentDemography { seed } => seed,
            GenotypeEpochInitialization::SyntheticStress => {
                panic!("initialization census is defined only for CurrentDemography")
            }
        };
        config.normalize();
        let mut runtime = Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_default_store()),
            true,
            None,
            None,
            None,
            true,
            false,
            false,
        );
        let census = *runtime
            .initialization_census
            .take()
            .expect("v3 initialization census was not returned by every worker");
        assert_eq!(census.seed, seed);
        (runtime, census)
    }

    /// Select the exchange mode for all test shards without changing process-wide
    /// environment variables.
    #[cfg(test)]
    pub(crate) fn new_with_exchange_mode_for_test(
        mut config: GenotypeEpochRuntimeConfig,
        mode: ExchangeModeOverride,
    ) -> Self {
        config.normalize();
        Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_default_store()),
            true,
            Some(mode),
            None,
            None,
            false,
            false,
            false,
        )
    }

    /// Tests supply a parameter store to compile the acquisition program and all its
    /// bundles. As in production, the exchange takes its persistence parameters from that
    /// program. There is no separate exchange override. `V3ScientificProgram` reads no
    /// persistence scalars, so it can use the default store here.
    #[cfg(test)]
    pub(crate) fn new_with_acquisition_store_for_test(
        mut config: GenotypeEpochRuntimeConfig,
        mode: ExchangeModeOverride,
        store: &crate::config::ParameterStore,
    ) -> Self {
        config.normalize();
        assert!(
            !(config.pin_workers && numa_local_programs_enabled()),
            "the acquisition override path does not build NUMA bundles: pin_workers would silently compile the default-store acquisition program"
        );
        Self::new_with_program_mode_persistence(
            config,
            Arc::new(V3ScientificProgram::from_default_store()),
            true,
            Some(mode),
            Some(Arc::new(AcquisitionProgram::from_store(store))),
            None,
            false,
            false,
            false,
        )
    }

    pub fn new_with_program(
        mut config: GenotypeEpochRuntimeConfig,
        program: Arc<V3ScientificProgram>,
    ) -> Self {
        config.normalize();
        Self::new_with_program_mode(config, program, false, None)
    }

    fn new_with_program_mode(
        mut config: GenotypeEpochRuntimeConfig,
        program: Arc<V3ScientificProgram>,
        default_program: bool,
        exchange_mode_override: Option<ExchangeModeOverride>,
    ) -> Self {
        config.normalize();
        Self::new_with_program_mode_persistence(
            config,
            program,
            default_program,
            exchange_mode_override,
            None,
            None,
            false,
            false,
            false,
        )
    }

    fn new_with_program_mode_persistence(
        mut config: GenotypeEpochRuntimeConfig,
        program: Arc<V3ScientificProgram>,
        default_program: bool,
        exchange_mode_override: Option<ExchangeModeOverride>,
        acquisition_override: Option<Arc<AcquisitionProgram>>,
        source_store: Option<&crate::config::ParameterStore>,
        capture_initialization_census: bool,
        capture_comparison_identity: bool,
        require_full_output_sources: bool,
    ) -> Self {
        config.normalize();
        assert!(
            !capture_comparison_identity || capture_initialization_census,
            "comparison identity requires initialization census capture"
        );
        let maximum_worker_people = (0..config.worker_count)
            .map(|worker_id| {
                let (start, end) = worker_population_range(
                    config.people,
                    config.worker_count,
                    config.worker_population_weights.as_deref(),
                    worker_id,
                );
                end - start
            })
            .max()
            .unwrap_or(0);
        // Check the largest share a worker will really own before building anything.
        check_worker_storage(maximum_worker_people).unwrap_or_else(|error| panic!("{error}"));
        let worker_cpu_ids = config
            .worker_cpu_ids
            .clone()
            .unwrap_or_else(|| (0..config.worker_count).collect());
        let mut program_bundles = if (default_program || source_store.is_some())
            && config.pin_workers
            && numa_local_programs_enabled()
        {
            build_numa_local_programs(
                &worker_cpu_ids,
                maximum_worker_people,
                config.acquisition_disruption_tier_width,
                config.acquisition_disruption_tier_count,
                source_store,
            )
            .unwrap_or_default()
        } else {
            Vec::new()
        };
        if program_bundles.is_empty() {
            program_bundles.push((
                usize::MAX,
                if let Some(store) = source_store {
                    assert!(
                        acquisition_override.is_none(),
                        "a full matched-baseline source cannot be combined with an acquisition-only override"
                    );
                    CompiledScientificPrograms::from_program_and_store_with_acquisition(
                        program,
                        store,
                        maximum_worker_people,
                        config.acquisition_disruption_tier_width,
                        config.acquisition_disruption_tier_count,
                        Arc::new(AcquisitionProgram::from_store(store)),
                    )
                } else {
                    match acquisition_override {
                    // This path builds no NUMA copies. Pass the same compiled acquisition
                    // program to each bundle and derive the exchange parameters from it
                    // below.
                    Some(acquisition) => CompiledScientificPrograms::from_program_with_acquisition(
                        program,
                        maximum_worker_people,
                        config.acquisition_disruption_tier_width,
                        config.acquisition_disruption_tier_count,
                        acquisition,
                    ),
                        None => CompiledScientificPrograms::from_program(
                            program,
                            maximum_worker_people,
                            config.acquisition_disruption_tier_width,
                            config.acquisition_disruption_tier_count,
                        ),
                    }
                },
            ));
        }
        // Reserve the largest normalized delay across all treatment bundles, including
        // NUMA copies. Each worker's schedule must fit even if the bundles differ.
        let post_infection_horizon_days = runtime_post_infection_horizon_days(
            config.acquisition_events || config.steady_state_clearance_replacement,
            program_bundles
                .iter()
                .map(|(_, bundle)| bundle.treatment.drug_evaluation_days()),
        );
        let primary_programs = &program_bundles[0].1;
        let comparison_program_binding = capture_comparison_identity.then(|| {
            let store = source_store.expect(
                "comparison identity requires one explicit matched-baseline input artifact",
            );
            let tree = primary_programs.compiled_identity(store.matched_baseline_identity_sha256());
            let binding = (tree.source_identity_sha256(), tree.root_sha256());
            for (_, programs) in program_bundles.iter().skip(1) {
                let candidate =
                    programs.compiled_identity(store.matched_baseline_identity_sha256());
                assert_eq!(
                    candidate.source_identity_sha256(),
                    binding.0,
                    "NUMA-local comparison program source identity drifted"
                );
                assert_eq!(
                    candidate.root_sha256(),
                    binding.1,
                    "NUMA-local comparison compiled-program root drifted"
                );
            }
            binding
        });
        let applicable_mechanism_mask_by_pair = (0..primary_programs.program.bacteria_count())
            .flat_map(|bacteria| {
                let program = &primary_programs.program;
                (0..program.drug_count()).map(move |drug| {
                    (0..program.mechanism_count()).fold(0u64, |mask, mechanism| {
                        mask | (u64::from(program.mechanism_applies(mechanism, bacteria, drug))
                            << mechanism)
                    })
                })
            })
            .collect();
        // Share one relaxed atomic flag among the epoch barrier, pipeline coordinator,
        // reservoir barriers and worker exit guards. If a worker exits, peers can stop
        // waiting for its generation.
        let fault = FaultSignal::new();
        let profile_exchange = Arc::new(
            ProfileReservoirExchange::new_with_resistance_masks(
                config.worker_count,
                primary_programs
                    .acquisition
                    .hospital_resistance_prune_susceptible_percent()
                    .to_vec(),
                applicable_mechanism_mask_by_pair,
                // Use the same persistence parameters for exchange and acquisition,
                // including when a test supplies a different store.
                primary_programs.acquisition.local_persistence_params(),
            )
            .with_fault(fault.clone()),
        );
        let persist_resistance_summary = std::env::var("AMR_V3_PERSIST_RESISTANCE_SUMMARY")
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true);
        let collect_contextual_resistance = contextual_resistance_summary_collection_enabled();
        let persist_contextual_resistance = persist_resistance_summary
            && collect_contextual_resistance
            && contextual_resistance_summary_persistence_enabled();
        let collect_genotype_detail = genotype_detail_summary_collection_enabled();
        let persist_genotype_detail =
            collect_genotype_detail && genotype_detail_summary_persistence_enabled();
        let summary_exchange = Arc::new(SummaryExchange::new(
            config.worker_count,
            primary_programs.program.bacteria_count(),
            primary_programs.program.drug_count(),
            primary_programs.program.mechanism_count(),
            config.native_summary_reduce,
            persist_resistance_summary,
            collect_contextual_resistance,
            persist_contextual_resistance,
            collect_genotype_detail,
            persist_genotype_detail,
        ));
        let track_testing_summary = testing_summary_collection_enabled();
        let track_infection_context_summary = infection_context_summary_collection_enabled();
        let track_current_state_summary = current_state_summary_collection_enabled();
        let collect_activity_summary = std::env::var("AMR_V3_COLLECT_ACTIVITY_SUMMARY")
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true);
        let persist_testing_summary =
            track_testing_summary && testing_summary_persistence_enabled();
        let persist_infection_context_summary =
            track_infection_context_summary && infection_context_summary_persistence_enabled();
        let persist_current_state_summary =
            track_current_state_summary && current_state_summary_persistence_enabled();
        let all_full_output_sources = persist_resistance_summary
            && collect_contextual_resistance
            && persist_contextual_resistance
            && collect_genotype_detail
            && persist_genotype_detail
            && collect_activity_summary
            && track_testing_summary
            && persist_testing_summary
            && track_infection_context_summary
            && persist_infection_context_summary
            && track_current_state_summary
            && persist_current_state_summary;
        if capture_comparison_identity {
            assert!(
                all_full_output_sources,
                "comparison identity requires all seven Full-output source families to be collected and retained"
            );
        } else if require_full_output_sources {
            assert!(
                all_full_output_sources,
                "requested Full output requires all seven source families to be collected and retained"
            );
        }
        let daily_summary_exchange = Arc::new(DailySummaryExchange::new(
            config.worker_count,
            DailySummaryLayout::new(primary_programs.program.bacteria_count()),
            collect_activity_summary,
            track_testing_summary,
            persist_testing_summary,
            track_infection_context_summary,
            persist_infection_context_summary,
            config.native_summary_reduce,
            primary_programs.program.drug_count(),
            track_current_state_summary,
            persist_current_state_summary,
        ));
        let regional_resistance_exchange = Arc::new(RegionalResistanceExchange::new(
            config.worker_count,
            primary_programs.program.bacteria_count(),
            primary_programs.program.drug_count(),
        ));
        #[cfg(feature = "v3-b17-mode-observer")]
        let b17_mode_observer = Arc::new(B17ModeObserverExchange::new());
        let epoch_exchange_barrier = Arc::new(
            if config.pin_workers {
                EpochBarrier::new_for_pinned_cpus(&worker_cpu_ids)
            } else {
                EpochBarrier::new(config.worker_count)
            }
            .with_fault(fault.clone()),
        );
        let pipelined_epoch_exchange =
            Arc::new(PipelinedEpochExchange::new(config.worker_count).with_fault(fault.clone()));
        // Serial and partitioned reducers write the same global cells. Resolve
        // their mutually exclusive schedules once before starting any workers.
        let exchange_mode =
            exchange_mode_override.unwrap_or_else(ExchangeModeOverride::from_environment);
        let (ready_tx, ready_rx) = mpsc::channel();
        let mut workers = Vec::with_capacity(config.worker_count);
        for worker_id in 0..config.worker_count {
            let (start, end) = worker_population_range(
                config.people,
                config.worker_count,
                config.worker_population_weights.as_deref(),
                worker_id,
            );
            let requested_cpu = config.pin_workers.then_some(worker_cpu_ids[worker_id]);
            let programs = requested_cpu
                .and_then(numa_node_for_cpu)
                .and_then(|node| {
                    program_bundles
                        .iter()
                        .find(|(candidate, _)| *candidate == node)
                })
                .map_or(&program_bundles[0].1, |(_, programs)| programs);
            let handle = spawn_worker(
                worker_id,
                start,
                end,
                requested_cpu,
                Some(exchange_mode),
                config.clone(),
                Arc::clone(&programs.program),
                Arc::clone(&programs.acquisition),
                Arc::clone(&programs.acquisition_envelopes),
                Arc::clone(&profile_exchange),
                Arc::clone(&programs.syndrome),
                Arc::clone(&programs.clinical),
                Arc::clone(&programs.testing),
                Arc::clone(&programs.care),
                Arc::clone(&programs.treatment),
                Arc::clone(&programs.resistance),
                Arc::clone(&programs.mortality),
                Arc::clone(&programs.lifecycle),
                Arc::clone(&programs.demography),
                Arc::clone(&summary_exchange),
                Arc::clone(&daily_summary_exchange),
                Arc::clone(&regional_resistance_exchange),
                #[cfg(feature = "v3-b17-mode-observer")]
                Arc::clone(&b17_mode_observer),
                Arc::clone(&epoch_exchange_barrier),
                Arc::clone(&pipelined_epoch_exchange),
                capture_initialization_census,
                capture_comparison_identity,
                ready_tx.clone(),
                fault.clone(),
            );
            match handle {
                Ok(handle) => workers.push(handle),
                Err(error) => {
                    // A failed spawn leaves the construction barrier short of a
                    // participant. Signal the fault before stopping and joining the
                    // workers already started. Report the original error and the number
                    // joined.
                    fault.set();
                    let joined = stop_and_join_workers(&mut workers);
                    panic!(
                        "v3 genotype worker {worker_id} should spawn ({error}); \
                         {joined} partially constructed workers stopped and joined"
                    );
                }
            }
        }
        drop(ready_tx);
        // Each worker drops its sender after one startup report. Once the last sender
        // drops, a missing report is visible as a disconnected channel even while healthy
        // workers wait for commands. Stop and join the partial worker set on failure.
        let census_seed = capture_initialization_census.then(|| match config.initialization {
            GenotypeEpochInitialization::CurrentDemography { seed } => seed,
            GenotypeEpochInitialization::SyntheticStress => {
                panic!("initialization census is defined only for CurrentDemography")
            }
        });
        let mut initialization_census =
            census_seed.map(|seed| Box::new(CurrentDemographyInitializationCensus::empty(0, seed)));
        let mut initialization_states = capture_comparison_identity.then(|| {
            (0..config.worker_count)
                .map(|_| None)
                .collect::<Vec<Option<Box<InitializedStateShardArtifact>>>>()
        });
        let mut ready_workers = vec![false; config.worker_count];
        let mut received = 0usize;
        while received < config.worker_count {
            match ready_rx.recv() {
                Ok(report) => {
                    if report.worker_id >= config.worker_count
                        || ready_workers[report.worker_id]
                        || report.initialization_census.is_some() != capture_initialization_census
                        || report.initialization_state.is_some() != capture_comparison_identity
                    {
                        fault.set();
                        let joined = stop_and_join_workers(&mut workers);
                        panic!(
                            "invalid v3 genotype worker startup report from {}; \
                             {joined} partially constructed workers stopped and joined",
                            report.worker_id
                        );
                    }
                    ready_workers[report.worker_id] = true;
                    if let Some(shard_census) = report.initialization_census {
                        initialization_census
                            .as_mut()
                            .expect("census capture state should exist")
                            .merge(*shard_census);
                    }
                    if let Some(initialization_state) = report.initialization_state {
                        initialization_states
                            .as_mut()
                            .expect("comparison-state capture should exist")[report.worker_id] =
                            Some(initialization_state);
                    }
                    received += 1;
                }
                Err(error) => {
                    fault.set();
                    let joined = stop_and_join_workers(&mut workers);
                    panic!(
                        "v3 genotype worker should initialize on its owner thread ({error}); \
                         {joined} partially constructed workers stopped and joined"
                    );
                }
            }
        }
        if let Some(census) = &initialization_census {
            assert_eq!(
                census.population, config.people as u64,
                "v3 initialization census population mismatch"
            );
            census.assert_complete();
        }
        let comparison_identity = if capture_comparison_identity {
            let census = initialization_census
                .as_ref()
                .expect("comparison identity requires the initialization census");
            assert_eq!(census.infection_nonzero_slots, 0);
            assert_eq!(census.carriage_nonzero_slots, 0);
            assert_eq!(census.treatment_nonzero_slots, 0);
            assert_eq!(census.infection_resistance_nonzero_slots, 0);
            assert_eq!(census.carriage_resistance_nonzero_slots, 0);
            let shards = initialization_states
                .expect("comparison-state capture should exist")
                .into_iter()
                .map(|state| *state.expect("comparison identity missing worker state"))
                .collect();
            let (source_identity, compiled_root) =
                comparison_program_binding.expect("comparison program binding should exist");
            Some(Box::new(V3MatchedBaselineComparisonIdentity::new(
                source_identity,
                compiled_root,
                V3BaselineProcessContract {
                    immune_clearance: config.immune_clearance,
                    steady_state_clearance_replacement: config.steady_state_clearance_replacement,
                    acquisition_events: config.acquisition_events,
                    microbiome_clearance: config.microbiome_clearance,
                    clinical_progression: config.clinical_progression,
                    diagnostic_testing: config.testing,
                    hospitalization: config.hospitalization,
                },
                census,
                shards,
            )))
        } else {
            None
        };
        Self {
            people: config.people,
            workers,
            summary_exchange,
            daily_summary_exchange,
            regional_resistance_exchange,
            #[cfg(feature = "v3-b17-mode-observer")]
            b17_mode_observer,
            epoch_txn_open: false,
            fault,
            post_infection_horizon_days,
            initialization_census,
            comparison_identity,
            #[cfg(test)]
            profile_exchange,
        }
    }

    /// Run `config.passes` epochs and aggregate the worker reports.
    ///
    /// # Exclusive access
    ///
    /// `&mut self` keeps dispatch, reply collection and log preparation and draining
    /// exclusive to one run. `SummaryExchange` and `DailySummaryExchange` rely on that
    /// exclusivity for their `UnsafeCell` logs. Each shard finishes its work before
    /// replying. The caller validates all replies before draining the logs. On success
    /// the persistent workers are idle and available for another run. Only `Drop` joins
    /// them.
    ///
    /// # Panics
    ///
    /// A panic between the first dispatch and validation of the last reply leaves the
    /// transaction open. Subsequent calls panic to prevent overlapping generations. Drop
    /// the poisoned runtime and construct a new one.
    ///
    /// Worker exit guards and channel failures signal surviving workers to leave
    /// coordination waits. `Drop` signals the same flag before stopping and joining the
    /// workers. Joins still wait for workers to exit.
    pub fn run(&mut self, config: GenotypeEpochRunConfig) -> GenotypeEpochRunReport {
        self.run_observed(config, None)
    }

    pub(crate) fn run_observed(
        &mut self,
        config: GenotypeEpochRunConfig,
        journeys: Option<journeys::Selection>,
    ) -> GenotypeEpochRunReport {
        self.run_epochs(config, journeys, RunLifetime::Resumable)
    }

    /// Consume the runtime before bounding queue storage. A resumable run's
    /// last pass is only a batch boundary and must retain future wakeups.
    pub(super) fn run_terminal_observed(
        mut self,
        config: GenotypeEpochRunConfig,
        journeys: Option<journeys::Selection>,
    ) -> (GenotypeEpochRunReport, CompletedEpochRuntime) {
        let report = self.run_epochs(config, journeys, RunLifetime::Terminal);
        (report, CompletedEpochRuntime(self))
    }

    fn run_epochs(
        &mut self,
        mut config: GenotypeEpochRunConfig,
        journeys: Option<journeys::Selection>,
        lifetime: RunLifetime,
    ) -> GenotypeEpochRunReport {
        assert!(
            !self.epoch_txn_open,
            "GenotypeEpochRuntime is poisoned: a previous `run` did not \
             complete its dispatch/reply transaction (worker, channel, or \
             caller-side panic). Failing closed rather than overlapping the \
             in-flight generation; drop this runtime and construct a fresh \
             one."
        );
        #[cfg(all(feature = "v3-b17-mode-observer", not(test)))]
        if self.b17_mode_observer.enabled() {
            assert_eq!(
                config.epoch_start, 0,
                "v3-b17-mode-observer runtime requires epoch_start 0"
            );
            assert_eq!(
                config.passes, B17_MODE_OBSERVER_HORIZON_DAYS,
                "v3-b17-mode-observer runtime requires exactly {B17_MODE_OBSERVER_HORIZON_DAYS} passes"
            );
            assert_eq!(
                config.calibration_collect_stride, 0,
                "v3-b17-mode-observer runtime requires state-only calibration collection"
            );
        }
        // Check the terminal day before preparing logs, opening the transaction,
        // dispatching workers or changing timing, reports or model state. Reject overflow
        // and the reserved missing-day sentinel.
        config.passes = config.passes.max(1);
        let terminal_day = config
            .epoch_start
            .checked_add(
                u64::try_from(config.passes - 1)
                    .expect("v3 terminal-day preflight: pass offset does not fit u64"),
            )
            .expect("v3 terminal-day preflight: terminal day overflows u64");
        assert!(
            terminal_day < u64::from(u32::MAX),
            "v3 terminal-day preflight: terminal day {terminal_day} must be below u32::MAX"
        );
        #[cfg(all(
            feature = "v3-compact-pair-state",
            not(feature = "v3-versioned-pair-events")
        ))]
        assert!(
            terminal_day < u64::from(u16::MAX),
            "v3 terminal-day preflight: terminal day {terminal_day} must be below u16::MAX \
             in the compact representation"
        );
        // Include the effective post-infection evaluation delay so every due day fits in
        // a `u32`. The last valid due day is `u32::MAX`. The reserved delay is zero when
        // both scheduling routes are disabled.
        if self.post_infection_horizon_days > 0 {
            let horizon_day = terminal_day
                .checked_add(u64::from(self.post_infection_horizon_days))
                .expect(
                    "v3 terminal-day preflight: post-infection evaluation horizon \
                     overflows u64",
                );
            assert!(
                horizon_day <= u64::from(u32::MAX),
                "v3 terminal-day preflight: post-infection evaluation horizon day \
                 {horizon_day} exceeds the u32 due-day representation"
            );
        }
        let final_day = match lifetime {
            RunLifetime::Resumable => None,
            RunLifetime::Terminal => Some(terminal_day as u32),
        };
        #[cfg(feature = "v3-b17-mode-observer")]
        if self.b17_mode_observer.enabled() {
            self.b17_mode_observer.prepare(config.passes);
        }
        let daily_summary_rows = if config.calibration_collect_stride == 0 {
            0
        } else {
            (config.passes - 1) / config.calibration_collect_stride + 1
        };
        self.summary_exchange.prepare_log(daily_summary_rows);
        self.daily_summary_exchange.prepare_log(daily_summary_rows);
        let (reply_tx, reply_rx) = mpsc::channel();
        let start = Instant::now();
        // From the first dispatch until every reply is received and
        // validated, a panic anywhere in this window must poison the runtime
        // (see the fail-closed contract on `run`).
        self.epoch_txn_open = true;
        for worker in &self.workers {
            // Signal failure before panicking so workers already dispatched can leave
            // their coordination waits.
            if let Err(error) = worker.tx.send(WorkerCommand::Run {
                config,
                final_day,
                journeys,
                reply: reply_tx.clone(),
            }) {
                self.fault.set();
                panic!("v3 genotype worker should accept an epoch: {error}");
            }
        }
        drop(reply_tx);
        let mut workers = Vec::with_capacity(self.workers.len());
        for _ in 0..self.workers.len() {
            match reply_rx.recv() {
                Ok(report) => workers.push(report),
                // A worker's exit guard normally sets the flag. Set it again on channel
                // failure so the other workers can leave their waits even when the
                // channel alone failed.
                Err(error) => {
                    self.fault.set();
                    panic!("v3 genotype worker should report an epoch: {error}");
                }
            }
        }
        workers.sort_unstable_by_key(|worker| worker.worker_id);
        assert!(
            workers
                .iter()
                .all(|worker| worker.completed_passes == config.passes),
            "every v3 genotype worker must report all requested passes complete"
        );
        // Every reply is received and validated: the transaction is complete,
        // the persistent workers are idle on their command receivers, and the
        // log drains below run on this thread only.
        self.epoch_txn_open = false;
        #[cfg(feature = "v3-b17-mode-observer")]
        let b17_mode_observer = self
            .b17_mode_observer
            .enabled()
            .then(|| self.b17_mode_observer.finish(config.passes));
        let elapsed = start.elapsed();
        let resistance_summaries = self.summary_exchange.take_log();
        let genotype_detail_summaries = self.summary_exchange.take_genotype_detail_log();
        let mut daily_summaries = self.daily_summary_exchange.take_log();
        for worker in &mut workers {
            daily_summaries.merge_window(
                &worker.sti_summary,
                &worker.bone_summary,
                &worker.cdi_summary,
                &worker.bloodstream_summary,
                &worker.pathway_summary,
            );
            daily_summaries
                .apply_clinical_episode_patches(&mut worker.clinical_episode_output.patches);
        }
        let activity_summaries = self.daily_summary_exchange.take_activity_log();
        let testing_summaries = self.daily_summary_exchange.take_testing_log();
        let infection_context_summaries = self.daily_summary_exchange.take_infection_context_log();
        let current_state_summaries = self.daily_summary_exchange.take_current_state_log();
        let bacteria_count = workers
            .first()
            .map(|worker| worker.vaccinated_people_by_bacteria.len())
            .unwrap_or(0);
        let mut report = GenotypeEpochRunReport {
            people: self.people,
            worker_count: workers.len(),
            completed_passes: config.passes,
            carriage_records: 0,
            infection_records: 0,
            treatment_records: 0,
            treatment_cessation_evaluations: 0,
            treatment_stops: 0,
            treatment_initiation_strata: 0,
            treatment_initiation_eligible_people: 0,
            treatment_initiation_candidates: 0,
            treatment_starts: 0,
            treatment_toxicity_inputs: 0,
            treatment_toxicity_evaluations: 0,
            treatment_toxicity_stops: 0,
            treatment_tracking_updates: 0,
            treatment_failure_assessments: 0,
            treatment_failures: 0,
            treatment_failure_switches: 0,
            treatment_no_second_line: 0,
            treatment_restarts: 0,
            post_infection_evaluations: 0,
            post_infection_drug_used: 0,
            mortality_acute_people: 0,
            mortality_toxicity_groups: 0,
            mortality_toxicity_candidates: 0,
            mortality_background_groups: 0,
            mortality_background_envelope_candidates: 0,
            mortality_age_transitions: 0,
            host_age_transitions: 0,
            births: 0,
            birth_vaccinations: 0,
            birth_vaccination_witness_sum: 0,
            birth_vaccination_witness_xor: 0,
            vaccinated_people_by_bacteria: vec![0; bacteria_count],
            deaths_total: 0,
            deaths_background: 0,
            deaths_sepsis: 0,
            deaths_infection_non_sepsis: 0,
            deaths_drug_toxicity: 0,
            immunodeficiency_transitions: 0,
            immunodeficiency_onsets: 0,
            immunodeficiency_recoveries: 0,
            travel_groups: 0,
            travel_departure_candidates: 0,
            travel_departures: 0,
            travel_returns: 0,
            mechanism_events: 0,
            hgt_mechanism_evaluations: 0,
            hgt_transfers: 0,
            hgt_donor_predicate_rejections: 0,
            activity_pairs: 0,
            infection_updates: 0,
            clearance_candidates: 0,
            immune_clearance_events: 0,
            mdr_tb_multidrug_bonus_applications: 0,
            drug_assisted_infection_clearances: 0,
            drug_assisted_carriage_clearance_draws: 0,
            drug_assisted_carriage_clearances: 0,
            microbiome_acquisition_candidates: 0,
            microbiome_acquisition_eligible_candidates: 0,
            microbiome_acquisition_events: 0,
            microbiome_acquisition_treated_events: 0,
            microbiome_same_day_clearances: 0,
            microbiome_same_day_treated_clearances: 0,
            infection_acquisition_candidates: 0,
            infection_acquisition_eligible_candidates: 0,
            infection_acquisition_events: 0,
            infection_prevented_events: 0,
            acquisition_expected_hazard: None,
            local_persistence_incorporations_infection: 0,
            local_persistence_incorporations_carriage: 0,
            local_persistence_sample_hits_infection: 0,
            local_persistence_sample_hits_carriage: 0,
            acquisition_native_full_evaluation_applies: 0,
            microbiome_clearance_events: 0,
            symptom_onset_evaluations: 0,
            symptom_onsets: 0,
            sepsis_onset_evaluations: 0,
            sepsis_onsets: 0,
            sepsis_recovery_evaluations: 0,
            sepsis_recoveries: 0,
            bacterial_test_evaluations: 0,
            bacterial_identifications: 0,
            resistance_test_evaluations: 0,
            resistance_tests_initiated: 0,
            resistance_result_evaluations: 0,
            resistance_results: 0,
            diagnostic_records: 0,
            #[cfg(any(test, debug_assertions))]
            pre_rule_diagnostic_records: 0,
            serious_resistance_records: 0,
            serious_resistance_people: 0,
            symptomatic_infection_records: 0,
            sepsis_infection_records: 0,
            symptomatic_people: 0,
            sepsis_people: 0,
            alive_people: 0,
            unborn_people: 0,
            hospital_admission_groups: 0,
            hospital_admission_candidates: 0,
            hospital_admissions: 0,
            hospital_discharges: 0,
            hospitalized_people: 0,
            profile_feedback_evaluations: 0,
            profile_reservoir_profiles: 0,
            unique_profiles: 0,
            active_profiles: 0,
            profile_bytes: 0,
            profiles_reclaimed: 0,
            calibration_collect_count: 0,
            calibration_profile_cells: 0,
            clinical_diagnostic_episode_high_water: 0,
            clinical_sepsis_episode_high_water: 0,
            clinical_patch_high_water: 0,
            clinical_episode_capacity_bytes: 0,
            clinical_patch_capacity_bytes: 0,
            clinical_treatment_context_capacity_bytes: 0,
            clinical_activity_snapshot_capacity_bytes: 0,
            clinical_horizon_censored: 0,
            daily_summaries,
            activity_summaries,
            testing_summaries,
            infection_context_summaries,
            current_state_summaries,
            resistance_summaries,
            genotype_detail_summaries,
            #[cfg(feature = "v3-b17-mode-observer")]
            b17_mode_observer,
            elapsed,
            workers,
            checksum: 0,
        };
        for worker in &report.workers {
            report.carriage_records += worker.carriage_records;
            report.infection_records += worker.infection_records;
            report.treatment_records += worker.treatment_records;
            report.treatment_cessation_evaluations += worker.treatment_cessation_evaluations;
            report.treatment_stops += worker.treatment_stops;
            report.treatment_initiation_strata += worker.treatment_initiation_strata;
            report.treatment_initiation_eligible_people +=
                worker.treatment_initiation_eligible_people;
            report.treatment_initiation_candidates += worker.treatment_initiation_candidates;
            report.treatment_starts += worker.treatment_starts;
            report.treatment_toxicity_inputs += worker.treatment_toxicity_inputs;
            report.treatment_toxicity_evaluations += worker.treatment_toxicity_evaluations;
            report.treatment_toxicity_stops += worker.treatment_toxicity_stops;
            report.treatment_tracking_updates += worker.treatment_tracking_updates;
            report.treatment_failure_assessments += worker.treatment_failure_assessments;
            report.treatment_failures += worker.treatment_failures;
            report.treatment_failure_switches += worker.treatment_failure_switches;
            report.treatment_no_second_line += worker.treatment_no_second_line;
            report.treatment_restarts += worker.treatment_restarts;
            report.post_infection_evaluations += worker.post_infection_evaluations;
            report.post_infection_drug_used += worker.post_infection_drug_used;
            report.mortality_acute_people += worker.mortality_acute_people;
            report.mortality_toxicity_groups += worker.mortality_toxicity_groups;
            report.mortality_toxicity_candidates += worker.mortality_toxicity_candidates;
            report.mortality_background_groups += worker.mortality_background_groups;
            report.mortality_background_envelope_candidates +=
                worker.mortality_background_envelope_candidates;
            report.mortality_age_transitions += worker.mortality_age_transitions;
            report.host_age_transitions += worker.host_age_transitions;
            report.births += worker.births;
            report.birth_vaccinations += worker.birth_vaccinations;
            report.birth_vaccination_witness_sum = report
                .birth_vaccination_witness_sum
                .wrapping_add(worker.birth_vaccination_witness_sum);
            report.birth_vaccination_witness_xor ^= worker.birth_vaccination_witness_xor;
            for (total, &count) in report
                .vaccinated_people_by_bacteria
                .iter_mut()
                .zip(&worker.vaccinated_people_by_bacteria)
            {
                *total += count;
            }
            report.deaths_total += worker.deaths_total;
            report.deaths_background += worker.deaths_background;
            report.deaths_sepsis += worker.deaths_sepsis;
            report.deaths_infection_non_sepsis += worker.deaths_infection_non_sepsis;
            report.deaths_drug_toxicity += worker.deaths_drug_toxicity;
            report.immunodeficiency_transitions += worker.immunodeficiency_transitions;
            report.immunodeficiency_onsets += worker.immunodeficiency_onsets;
            report.immunodeficiency_recoveries += worker.immunodeficiency_recoveries;
            report.travel_groups += worker.travel_groups;
            report.travel_departure_candidates += worker.travel_departure_candidates;
            report.travel_departures += worker.travel_departures;
            report.travel_returns += worker.travel_returns;
            report.mechanism_events += worker.mechanism_events;
            report.hgt_mechanism_evaluations += worker.hgt_mechanism_evaluations;
            report.hgt_transfers += worker.hgt_transfers;
            report.hgt_donor_predicate_rejections += worker.hgt_donor_predicate_rejections;
            report.activity_pairs += worker.activity_pairs;
            report.infection_updates += worker.infection_updates;
            report.clearance_candidates += worker.clearance_candidates;
            report.immune_clearance_events += worker.immune_clearance_events;
            report.mdr_tb_multidrug_bonus_applications +=
                worker.mdr_tb_multidrug_bonus_applications;
            report.drug_assisted_infection_clearances += worker.drug_assisted_infection_clearances;
            report.drug_assisted_carriage_clearance_draws +=
                worker.drug_assisted_carriage_clearance_draws;
            report.drug_assisted_carriage_clearances += worker.drug_assisted_carriage_clearances;
            report.microbiome_acquisition_candidates += worker.microbiome_acquisition_candidates;
            report.microbiome_acquisition_eligible_candidates +=
                worker.microbiome_acquisition_eligible_candidates;
            report.microbiome_acquisition_events += worker.microbiome_acquisition_events;
            report.microbiome_acquisition_treated_events +=
                worker.microbiome_acquisition_treated_events;
            report.microbiome_same_day_clearances += worker.microbiome_same_day_clearances;
            report.microbiome_same_day_treated_clearances +=
                worker.microbiome_same_day_treated_clearances;
            report.infection_acquisition_candidates += worker.infection_acquisition_candidates;
            report.infection_acquisition_eligible_candidates +=
                worker.infection_acquisition_eligible_candidates;
            report.infection_acquisition_events += worker.infection_acquisition_events;
            report.infection_prevented_events += worker.infection_prevented_events;
            if let Some(worker_expected_hazard) = worker.acquisition_expected_hazard.as_ref() {
                if let Some(expected_hazard) = report.acquisition_expected_hazard.as_mut() {
                    expected_hazard.merge(worker_expected_hazard);
                } else {
                    report.acquisition_expected_hazard = Some(worker_expected_hazard.clone());
                }
            }
            report.local_persistence_incorporations_infection +=
                worker.local_persistence_incorporations_infection;
            report.local_persistence_incorporations_carriage +=
                worker.local_persistence_incorporations_carriage;
            report.local_persistence_sample_hits_infection +=
                worker.local_persistence_sample_hits_infection;
            report.local_persistence_sample_hits_carriage +=
                worker.local_persistence_sample_hits_carriage;
            report.acquisition_native_full_evaluation_applies +=
                worker.acquisition_native_full_evaluation_applies;
            report.microbiome_clearance_events += worker.microbiome_clearance_events;
            report.symptom_onset_evaluations += worker.symptom_onset_evaluations;
            report.symptom_onsets += worker.symptom_onsets;
            report.sepsis_onset_evaluations += worker.sepsis_onset_evaluations;
            report.sepsis_onsets += worker.sepsis_onsets;
            report.sepsis_recovery_evaluations += worker.sepsis_recovery_evaluations;
            report.sepsis_recoveries += worker.sepsis_recoveries;
            report.bacterial_test_evaluations += worker.bacterial_test_evaluations;
            report.bacterial_identifications += worker.bacterial_identifications;
            report.resistance_test_evaluations += worker.resistance_test_evaluations;
            report.resistance_tests_initiated += worker.resistance_tests_initiated;
            report.resistance_result_evaluations += worker.resistance_result_evaluations;
            report.resistance_results += worker.resistance_results;
            report.diagnostic_records += worker.diagnostic_records;
            #[cfg(any(test, debug_assertions))]
            {
                report.pre_rule_diagnostic_records += worker.pre_rule_diagnostic_records;
            }
            report.serious_resistance_records += worker.serious_resistance_records;
            report.serious_resistance_people += worker.serious_resistance_people;
            report.symptomatic_infection_records += worker.symptomatic_infection_records;
            report.sepsis_infection_records += worker.sepsis_infection_records;
            report.symptomatic_people += worker.symptomatic_people;
            report.sepsis_people += worker.sepsis_people;
            report.alive_people += worker.alive_people;
            report.unborn_people += worker.unborn_people;
            report.hospital_admission_groups += worker.hospital_admission_groups;
            report.hospital_admission_candidates += worker.hospital_admission_candidates;
            report.hospital_admissions += worker.hospital_admissions;
            report.hospital_discharges += worker.hospital_discharges;
            report.hospitalized_people += worker.hospitalized_people;
            report.profile_feedback_evaluations = report
                .profile_feedback_evaluations
                .max(worker.profile_feedback_evaluations);
            report.profile_reservoir_profiles = report
                .profile_reservoir_profiles
                .max(worker.profile_reservoir_profiles);
            report.unique_profiles += worker.unique_profiles;
            report.active_profiles += worker.active_profiles;
            report.profile_bytes += worker.profile_bytes;
            report.profiles_reclaimed += worker.profiles_reclaimed;
            report.calibration_profile_cells += worker.calibration_profile_cells;
            report.clinical_diagnostic_episode_high_water +=
                worker.clinical_episode_output.diagnostic_len_high_water;
            report.clinical_sepsis_episode_high_water +=
                worker.clinical_episode_output.sepsis_len_high_water;
            report.clinical_patch_high_water += worker.clinical_episode_output.patch_len_high_water;
            report.clinical_episode_capacity_bytes +=
                worker.clinical_episode_output.diagnostic_capacity_bytes
                    + worker.clinical_episode_output.sepsis_capacity_bytes;
            report.clinical_patch_capacity_bytes +=
                worker.clinical_episode_output.patch_capacity_bytes;
            report.clinical_treatment_context_capacity_bytes += worker
                .clinical_episode_output
                .treatment_context_capacity_bytes;
            report.clinical_activity_snapshot_capacity_bytes += worker
                .clinical_episode_output
                .activity_snapshot_capacity_bytes;
            report.clinical_horizon_censored += worker.clinical_episode_output.horizon_censored;
            report.checksum ^= worker.checksum;
        }
        assert!(
            report
                .workers
                .iter()
                .all(|worker| worker.profile_feedback_evaluations
                    == report.profile_feedback_evaluations),
            "v3 workers disagree on completed profile-feedback rounds"
        );
        report.calibration_collect_count = (0..config.passes)
            .filter(|pass| {
                config.calibration_collect_stride != 0
                    && pass % config.calibration_collect_stride == 0
            })
            .count() as u64;
        report
    }
}

fn worker_population_range(
    people: usize,
    worker_count: usize,
    weights: Option<&[u32]>,
    worker_id: usize,
) -> (usize, usize) {
    let Some(weights) = weights else {
        // Widen first. The product can exceed usize even though the quotient fits.
        let boundary = |id: usize| (people as u128 * id as u128 / worker_count as u128) as usize;
        return (boundary(worker_id), boundary(worker_id + 1));
    };
    let total_weight = weights
        .iter()
        .map(|&weight| u128::from(weight))
        .sum::<u128>();
    let prefix_weight = weights[..worker_id]
        .iter()
        .map(|&weight| u128::from(weight))
        .sum::<u128>();
    let end_weight = prefix_weight + u128::from(weights[worker_id]);
    let start = ((people as u128) * prefix_weight / total_weight) as usize;
    let end = ((people as u128) * end_weight / total_weight) as usize;
    assert!(
        end > start,
        "v3 worker population weight produced an empty owner shard"
    );
    (start, end)
}

impl Drop for GenotypeEpochRuntime {
    fn drop(&mut self) {
        // Release any worker still waiting for a missing participant before requesting
        // shutdown and joining the threads.
        self.fault.set();
        for worker in &self.workers {
            let _ = worker.tx.send(WorkerCommand::Stop);
        }
        for worker in &mut self.workers {
            if let Some(join) = worker.join.take() {
                let _ = join.join();
            }
        }
    }
}

pub(crate) mod bloodstream;
pub(super) mod course;
mod external;
pub mod journeys;
mod late_ast;
pub(crate) mod pathways;
mod planned_courses;
mod regimen;
use crate::engine_v3::{bone_joint as bone, cdi, sti};
pub use course::CourseSummary;

#[derive(Default)]
struct InfectionSlab {
    // H. pylori and MDR-TB keep their existing natural history and access rules.
    course_centre: Option<f64>,
    course: Vec<course::Episode>,
    person: Vec<u32>,
    stream: Vec<u64>,
    any_mask: Vec<u64>,
    majority_mask: Vec<u64>,
    profile: Vec<GenotypeProfileId>,
    syndrome: Vec<u8>,
    level: Vec<f64>,
    baseline_change: Vec<f64>,
    response_multiplier: Vec<f64>,
    level_at_treatment_start: Vec<f64>,
    days_on_treatment: Vec<i32>,
    treatment_failure_assessed: Vec<u8>,
    treatment_tracking_position: Vec<u32>,
    treatment_tracking_records: Vec<u32>,
    drug_stopped_with_infection_day: Vec<i32>,
    level_at_drug_cessation: Vec<f64>,
    stopped_drug: Vec<u8>,
    restart_window_assessed: Vec<u8>,
    restart_tracking_position: Vec<u32>,
    restart_tracking_records: Vec<u32>,
    antibiotic_effect: Vec<f64>,
    /// Output-only v1 D16 stored-activity threshold mask by drug. `None` keeps
    /// the output-disabled path at zero bytes and zero per-record writes.
    output_effective_drug_mask: Option<Vec<u64>>,
    resistance_activity_eligible_day: Vec<u32>,
    clearance_base_log_odds: Vec<f64>,
    clearance_duration_days: Vec<u16>,
    clinical_flags: Vec<u8>,
    // Uninterrupted active spell for minimum time before recovery.
    // The episode clock used by mortality can span a brief improvement.
    sepsis_duration_days: Vec<u16>,
    diagnostic_slot: Vec<u32>,
    person_link: Vec<u32>,
}

impl InfectionSlab {
    fn current_indication(&self, i: usize) -> bool {
        self.course_centre.is_none()
            || (self.level[i] > INFECTION_EPS
                && self.clinical_flags[i]
                    & (INFECTION_CLINICAL_SYMPTOMATIC | INFECTION_CLINICAL_SEPSIS)
                    != 0)
    }

    fn observe_presentation(&self, i: usize, bacteria: usize, acc: &mut ActiveSyndromeAccumulator) {
        let symptomatic = self.clinical_flags[i] & INFECTION_CLINICAL_SYMPTOMATIC != 0;
        acc.observe(
            bacteria,
            self.level[i],
            symptomatic,
            self.syndrome[i] as usize,
        );
        // Preserve the focus. Only evidence available to the clinician can change
        // eligibility for local UTI agents or the empirical treatment context.
        if self.course_centre.is_some() && self.course[i].bloodstream_involvement_known {
            acc.observe(bacteria, self.level[i], symptomatic, course::BLOOD as usize);
        }
    }
    #[inline]
    fn len(&self) -> usize {
        self.person.len()
    }

    fn enable_output_activity_tracking(&mut self) {
        assert!(
            self.output_effective_drug_mask.is_none(),
            "infection output activity state leaked across run boundaries"
        );
        self.output_effective_drug_mask = Some(vec![0; self.len()]);
    }

    fn disable_output_activity_tracking(&mut self) -> usize {
        self.output_effective_drug_mask
            .take()
            .map_or(0, |masks| masks.capacity() * std::mem::size_of::<u64>())
    }

    #[inline]
    fn output_effective_drug_mask(&self, record: usize) -> u64 {
        self.output_effective_drug_mask
            .as_ref()
            .map_or(0, |masks| masks[record])
    }

    fn push(
        &mut self,
        person: u32,
        stream: u64,
        any_mask: u64,
        majority_mask: u64,
        profile: GenotypeProfileId,
        syndrome: u8,
        level: f64,
        baseline_change: f64,
        response_multiplier: f64,
        resistance_activity_eligible_day: u32,
        clearance_base_log_odds: f64,
        clearance_duration_days: u16,
        hospital_acquired: bool,
        has_any_resistance: bool,
        carrier: bool,
    ) -> usize {
        assert!(
            syndrome <= 10,
            "infection syndrome id must be in the supported 0..=10 domain, got {syndrome}"
        );
        let record = self.person.len();
        self.person.push(person);
        self.stream.push(stream);
        self.any_mask.push(any_mask);
        self.majority_mask.push(majority_mask);
        self.profile.push(profile);
        self.syndrome.push(syndrome);
        self.course.push(course::Episode::new(
            stream,
            syndrome,
            self.course_centre.unwrap_or_default(),
        ));
        self.level.push(level);
        self.baseline_change.push(baseline_change);
        self.response_multiplier.push(response_multiplier);
        self.level_at_treatment_start.push(f64::NAN);
        self.days_on_treatment.push(-1);
        self.treatment_failure_assessed.push(0);
        self.treatment_tracking_position.push(NO_TRACKING_POSITION);
        self.drug_stopped_with_infection_day.push(i32::MIN);
        self.level_at_drug_cessation.push(f64::NAN);
        self.stopped_drug.push(u8::MAX);
        self.restart_window_assessed.push(0);
        self.restart_tracking_position.push(NO_TRACKING_POSITION);
        self.antibiotic_effect.push(0.0);
        if let Some(masks) = self.output_effective_drug_mask.as_mut() {
            masks.push(0);
        }
        self.resistance_activity_eligible_day
            .push(resistance_activity_eligible_day);
        self.clearance_base_log_odds.push(clearance_base_log_odds);
        self.clearance_duration_days.push(clearance_duration_days);
        self.clinical_flags.push(
            u8::from(hospital_acquired) * INFECTION_HOSPITAL_ACQUIRED
                | u8::from(has_any_resistance) * INFECTION_ANY_RESISTANCE
                | u8::from(carrier) * INFECTION_CARRIER,
        );
        self.sepsis_duration_days.push(0);
        self.diagnostic_slot.push(NO_DIAGNOSTIC_SLOT);
        self.person_link.push(NO_PERSON_INFECTION_LINK);
        record
    }

    fn swap_remove(&mut self, record: usize) -> (GenotypeProfileId, u8, u32, u32, Option<u32>) {
        let removed_link = self.person_link[record];
        self.remove_treatment_tracking(record);
        self.remove_restart_tracking(record);
        self.person.swap_remove(record);
        self.stream.swap_remove(record);
        self.any_mask.swap_remove(record);
        self.majority_mask.swap_remove(record);
        let profile = self.profile.swap_remove(record);
        self.syndrome.swap_remove(record);
        self.course.swap_remove(record);
        self.level.swap_remove(record);
        self.baseline_change.swap_remove(record);
        self.response_multiplier.swap_remove(record);
        self.level_at_treatment_start.swap_remove(record);
        self.days_on_treatment.swap_remove(record);
        self.treatment_failure_assessed.swap_remove(record);
        self.treatment_tracking_position.swap_remove(record);
        self.drug_stopped_with_infection_day.swap_remove(record);
        self.level_at_drug_cessation.swap_remove(record);
        self.stopped_drug.swap_remove(record);
        self.restart_window_assessed.swap_remove(record);
        self.restart_tracking_position.swap_remove(record);
        self.antibiotic_effect.swap_remove(record);
        if let Some(masks) = self.output_effective_drug_mask.as_mut() {
            masks.swap_remove(record);
        }
        self.resistance_activity_eligible_day.swap_remove(record);
        self.clearance_base_log_odds.swap_remove(record);
        self.clearance_duration_days.swap_remove(record);
        let clinical_flags = self.clinical_flags.swap_remove(record);
        self.sepsis_duration_days.swap_remove(record);
        let diagnostic_slot = self.diagnostic_slot.swap_remove(record);
        self.person_link.swap_remove(record);
        if record < self.person.len() {
            let treatment_position = self.treatment_tracking_position[record];
            if treatment_position != NO_TRACKING_POSITION {
                self.treatment_tracking_records[treatment_position as usize] = record as u32;
            }
            let restart_position = self.restart_tracking_position[record];
            if restart_position != NO_TRACKING_POSITION {
                self.restart_tracking_records[restart_position as usize] = record as u32;
            }
        }
        let moved_link = (record < self.person.len()).then(|| self.person_link[record]);
        (
            profile,
            clinical_flags,
            diagnostic_slot,
            removed_link,
            moved_link,
        )
    }

    fn mark_treatment_course(
        &mut self,
        record: usize,
        starting_level: f64,
        response_multiplier: f64,
    ) {
        if self.treatment_tracking_position[record] == NO_TRACKING_POSITION {
            self.treatment_tracking_position[record] = self
                .treatment_tracking_records
                .len()
                .try_into()
                .expect("v3 treatment tracking frontier exceeds u32");
            self.treatment_tracking_records.push(record as u32);
        }
        self.level_at_treatment_start[record] = starting_level;
        self.days_on_treatment[record] = 0;
        self.treatment_failure_assessed[record] = 0;
        self.response_multiplier[record] = response_multiplier;
    }

    fn clear_treatment_tracking(&mut self, record: usize, base_response_multiplier: f64) {
        self.remove_treatment_tracking(record);
        self.level_at_treatment_start[record] = f64::NAN;
        self.days_on_treatment[record] = -1;
        self.treatment_failure_assessed[record] = 0;
        self.response_multiplier[record] = base_response_multiplier;
    }

    fn mark_restart_tracking(&mut self, record: usize, day: u64, drug: usize) {
        if self.restart_tracking_position[record] == NO_TRACKING_POSITION {
            self.restart_tracking_position[record] = self
                .restart_tracking_records
                .len()
                .try_into()
                .expect("v3 restart tracking frontier exceeds u32");
            self.restart_tracking_records.push(record as u32);
        }
        self.drug_stopped_with_infection_day[record] =
            day.try_into().expect("v3 restart day exceeds i32");
        self.level_at_drug_cessation[record] = self.level[record];
        self.stopped_drug[record] = drug.try_into().expect("v3 stopped drug exceeds u8");
        self.restart_window_assessed[record] = 0;
    }

    fn clear_restart_tracking(&mut self, record: usize) {
        self.remove_restart_tracking(record);
        self.drug_stopped_with_infection_day[record] = i32::MIN;
        self.level_at_drug_cessation[record] = f64::NAN;
        self.stopped_drug[record] = u8::MAX;
        self.restart_window_assessed[record] = 0;
    }

    fn finish_restart_assessment(&mut self, record: usize) {
        self.remove_restart_tracking(record);
        self.drug_stopped_with_infection_day[record] = i32::MIN;
        self.level_at_drug_cessation[record] = f64::NAN;
        self.stopped_drug[record] = u8::MAX;
        debug_assert_eq!(self.restart_window_assessed[record], 1);
    }

    fn remove_treatment_tracking(&mut self, record: usize) {
        let position = self.treatment_tracking_position[record];
        if position == NO_TRACKING_POSITION {
            return;
        }
        let position = position as usize;
        self.treatment_tracking_records.swap_remove(position);
        self.treatment_tracking_position[record] = NO_TRACKING_POSITION;
        if position < self.treatment_tracking_records.len() {
            let moved = self.treatment_tracking_records[position] as usize;
            self.treatment_tracking_position[moved] = position as u32;
        }
    }

    fn remove_restart_tracking(&mut self, record: usize) {
        let position = self.restart_tracking_position[record];
        if position == NO_TRACKING_POSITION {
            return;
        }
        let position = position as usize;
        self.restart_tracking_records.swap_remove(position);
        self.restart_tracking_position[record] = NO_TRACKING_POSITION;
        if position < self.restart_tracking_records.len() {
            let moved = self.restart_tracking_records[position] as usize;
            self.restart_tracking_position[moved] = position as u32;
        }
    }

    #[cfg(any(test, debug_assertions))]
    fn assert_tracking_invariants(&self) {
        for (position, &record) in self.treatment_tracking_records.iter().enumerate() {
            assert_eq!(
                self.treatment_tracking_position[record as usize] as usize,
                position
            );
            assert!(!self.level_at_treatment_start[record as usize].is_nan());
        }
        for (position, &record) in self.restart_tracking_records.iter().enumerate() {
            assert_eq!(
                self.restart_tracking_position[record as usize] as usize,
                position
            );
            assert_ne!(
                self.drug_stopped_with_infection_day[record as usize],
                i32::MIN
            );
        }
    }
}

#[derive(Default)]
struct DiagnosticStore {
    initiated_day: Vec<u32>,
    sampled_profile: Vec<GenotypeProfileId>,
    result_profile: Vec<GenotypeProfileId>,
    result_error_mask: Vec<u64>,
    free_slots: Vec<u32>,
    active_records: usize,
}

impl DiagnosticStore {
    fn allocate(&mut self) -> u32 {
        self.active_records += 1;
        if let Some(slot) = self.free_slots.pop() {
            let idx = slot as usize;
            debug_assert_eq!(self.initiated_day[idx], NO_DIAGNOSTIC_DAY);
            debug_assert!(!self.result_profile[idx].is_valid());
            debug_assert_eq!(self.result_error_mask[idx], 0);
            return slot;
        }
        let slot: u32 = self
            .initiated_day
            .len()
            .try_into()
            .expect("v3 diagnostic slot overflow");
        self.initiated_day.push(NO_DIAGNOSTIC_DAY);
        self.sampled_profile.push(GenotypeProfileId::INVALID);
        self.result_profile.push(GenotypeProfileId::INVALID);
        self.result_error_mask.push(0);
        slot
    }

    fn release(&mut self, slot: u32) -> GenotypeProfileId {
        let idx = slot as usize;
        // A pending or a reported panel owns exactly one retained reference.
        let sample = self.take_sample(slot);
        let result_profile = if sample.is_valid() {
            debug_assert!(!self.result_profile[idx].is_valid());
            sample
        } else {
            self.result_profile[idx]
        };
        self.initiated_day[idx] = NO_DIAGNOSTIC_DAY;
        self.result_profile[idx] = GenotypeProfileId::INVALID;
        self.result_error_mask[idx] = 0;
        self.free_slots.push(slot);
        self.active_records -= 1;
        result_profile
    }

    #[inline]
    fn initiated_day(&self, slot: u32) -> u32 {
        self.initiated_day[slot as usize]
    }

    #[inline]
    fn take_sample(&mut self, slot: u32) -> GenotypeProfileId {
        std::mem::replace(
            &mut self.sampled_profile[slot as usize],
            GenotypeProfileId::INVALID,
        )
    }

    fn order_ast(&mut self, slot: u32, day: u32, sample: GenotypeProfileId) {
        debug_assert!(sample.is_valid() && !self.sampled_profile[slot as usize].is_valid());
        self.sampled_profile[slot as usize] = sample;
        self.initiate(slot, day);
    }

    fn initiate(&mut self, slot: u32, day: u32) {
        self.initiated_day[slot as usize] = day;
    }

    #[inline]
    fn result_profile(&self, slot: u32) -> GenotypeProfileId {
        self.result_profile[slot as usize]
    }

    #[inline]
    fn result_error_mask(&self, slot: u32) -> u64 {
        self.result_error_mask[slot as usize]
    }

    #[inline]
    fn set_result(&mut self, slot: u32, profile: GenotypeProfileId, error_mask: u64) {
        debug_assert!(profile.is_valid());
        self.result_profile[slot as usize] = profile;
        self.result_error_mask[slot as usize] = error_mask;
    }

    #[inline]
    fn clear_result(&mut self, slot: u32) -> GenotypeProfileId {
        let idx = slot as usize;
        let profile = self.result_profile[idx];
        self.initiated_day[idx] = NO_DIAGNOSTIC_DAY;
        self.result_profile[idx] = GenotypeProfileId::INVALID;
        self.result_error_mask[idx] = 0;
        profile
    }

    #[inline]
    fn active_records(&self) -> usize {
        self.active_records
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
struct InfectionProgressReport {
    updates: u64,
    mechanism_evaluations: u64,
    clearance_candidates: u64,
    immune_clearance_events: u64,
    symptom_onset_evaluations: u64,
    symptom_onsets: u64,
    bacterial_test_evaluations: u64,
    bacterial_identifications: u64,
    resistance_test_evaluations: u64,
    resistance_tests_initiated: u64,
    resistance_result_evaluations: u64,
    resistance_results: u64,
    /// EQ-01 P3 G1: infection resolutions classified as drug-assisted
    /// (upstream `InfectionResolutionType::DrugAssistedClearance`).
    drug_assisted_clearances: u64,
    /// EQ-01 P3 G1: carriage-clearance draws taken at a drug-assisted
    /// resolution of a carrier's infection.
    drug_assisted_carriage_clearance_draws: u64,
    /// EQ-01 P3 G1: carriage records cleared by those draws.
    drug_assisted_carriage_clearances: u64,
    checksum: u64,
}

/// One infection record queued for physical retirement by
/// `progress_infections`. EQ-01 P3 G1: the drug-assisted classification
/// travels with the record index, because the retirement loop pops indices and
/// swap-removes records; a separate per-index side list could desynchronise.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ClearanceCandidate {
    record: usize,
    drug_assisted: bool,
}

#[derive(Default)]
struct AcquisitionApplyReport {
    microbiome: AcquisitionGenerationReport,
    infection: AcquisitionGenerationReport,
    microbiome_treated_events: u64,
    treated_baseline_clearances: u64,
    infection_prevented: u64,
    same_day_microbiome_clearances: u64,
    same_day_treated_microbiome_clearances: u64,
    microbiome_progress_clearances: u64,
    microbiome_progress_mechanism_evaluations: u64,
    microbiome_progress_checksum: u64,
    microbiome_clearance_due_entries: u64,
    microbiome_clearance_absent_entries: u64,
    microbiome_clearance_superseded_entries: u64,
    local_persistence_incorporations_infection: u64,
    local_persistence_incorporations_carriage: u64,
    local_persistence_sample_hits_infection: u64,
    local_persistence_sample_hits_carriage: u64,
    native_full_evaluations: u64,
    /// Count calls where the native baseline postprocess ran without full evaluation.
    /// Tests read the actual kernel result because requested flags alone cannot establish
    /// which path ran.
    #[cfg(test)]
    scalar_postprocess_applies: u64,
    infection_generation_elapsed: Duration,
    microbiome_generation_elapsed: Duration,
    microbiome_evaluation_elapsed: Duration,
    genotype_activation_elapsed: Duration,
    pair_commit_elapsed: Duration,
    infection_application_elapsed: Duration,
    microbiome_progression_elapsed: Duration,
    checksum: u64,
}

#[derive(Clone, Copy)]
struct PendingMicrobiomeAcquisition {
    mask: u64,
    person: u32,
    clearance_due: u32,
    profile: GenotypeProfileId,
    bacteria: u8,
    resistance_dynamic: bool,
    from_local_persistence: bool,
}

const _: [(); 24] = [(); std::mem::size_of::<PendingMicrobiomeAcquisition>()];

#[derive(Clone, Copy)]
struct MicrobiomeProgressionExposure {
    level: f64,
    potency_base: u32,
    drug: u8,
}

const _: [(); 16] = [(); std::mem::size_of::<MicrobiomeProgressionExposure>()];

#[derive(Default)]
struct MortalityProgressReport {
    acute_people: u64,
    toxicity_groups: u64,
    toxicity_candidates: u64,
    background_groups: u64,
    background_envelope_candidates: u64,
    age_transitions: u64,
    deaths_total: u64,
    deaths_background: u64,
    deaths_sepsis: u64,
    deaths_infection_non_sepsis: u64,
    deaths_drug_toxicity: u64,
    checksum: u64,
}

/// Publish recipient state immediately but buffer each changed compartment's index
/// transition until the HGT phase ends. Replay in commit order so new donor memberships
/// become visible only on the next day. Direct callers outside the transaction update the
/// index immediately.
#[derive(Clone, Copy)]
struct BufferedHgtIndexUpdate {
    person: u32,
    bacteria: u8,
    has_infection: bool,
    infection_old: u64,
    infection_new: u64,
    microbiome_old: u64,
    microbiome_new: u64,
}

// At 40 bytes per buffered update, T updates require `40 * T` bytes of payload on the
// validated target.
const _: () = assert!(
    std::mem::size_of::<BufferedHgtIndexUpdate>() == 40,
    "BufferedHgtIndexUpdate must occupy 40 bytes"
);

/// Track the sparse set of `(person, bacteria, mechanism)` carriage bits added during
/// this HGT phase. Excluding these bits from donor checks preserves phase-start
/// membership. Both representations support exact lookups and use a fixed promotion
/// threshold. Clear the set at phase start and after the final flush.
enum HgtPhaseCarriageRaises {
    /// Linear scan while `len <= SMALL_LIMIT`; reused across phases.
    Small(Vec<(u32, u8, u8)>),
    /// Promoted past SMALL_LIMIT; O(1) average lookup. Lookup-only usage
    /// keeps results independent of hash iteration order.
    Set(std::collections::HashSet<(u32, u8, u8)>),
}

impl HgtPhaseCarriageRaises {
    /// Explicit adaptive threshold: at or below it, a linear scan of the
    /// small vector is cheaper than hashing and allocates nothing after
    /// the first phase reaches its high-water.
    const SMALL_LIMIT: usize = 16;

    fn new() -> Self {
        Self::Small(Vec::new())
    }

    fn clear(&mut self) {
        match self {
            Self::Small(vec) => vec.clear(),
            Self::Set(set) => set.clear(),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Small(vec) => vec.len(),
            Self::Set(set) => set.len(),
        }
    }

    fn insert(&mut self, person: u32, bacteria: u8, mechanism: u8) {
        let key = (person, bacteria, mechanism);
        match self {
            Self::Small(vec) => {
                if vec.contains(&key) {
                    return;
                }
                if vec.len() >= Self::SMALL_LIMIT {
                    let mut set = std::collections::HashSet::with_capacity(vec.len() * 2);
                    set.extend(vec.drain(..));
                    set.insert(key);
                    *self = Self::Set(set);
                    return;
                }
                vec.push(key);
            }
            Self::Set(set) => {
                set.insert(key);
            }
        }
    }

    fn contains(&self, person: u32, bacteria: u8, mechanism: u8) -> bool {
        let key = (person, bacteria, mechanism);
        match self {
            Self::Small(vec) => vec.contains(&key),
            Self::Set(set) => set.contains(&key),
        }
    }
}

#[derive(Clone, Copy)]
struct HgtBacteriaState {
    bacteria: u8,
    microbiome_record: u32,
    infection_record: u32,
    microbiome_mask: u64,
    infection_mask: u64,
    majority_mask: u64,
    added_mask: u64,
    syndrome: u8,
    /// Require a level strictly above `INFECTION_EPS` at read time for donor and
    /// recipient presence, compartment context, majority donation and recipient
    /// publication.
    infection_above_eps: bool,
}

impl HgtBacteriaState {
    fn new(bacteria: u8) -> Self {
        Self {
            bacteria,
            microbiome_record: u32::MAX,
            infection_record: u32::MAX,
            microbiome_mask: 0,
            infection_mask: 0,
            majority_mask: 0,
            added_mask: 0,
            syndrome: 0,
            infection_above_eps: false,
        }
    }

    #[cfg(test)]
    #[inline]
    fn stored_mask(self) -> u64 {
        self.microbiome_mask | self.infection_mask
    }

    #[cfg(test)]
    #[inline]
    fn combined_mask(self) -> u64 {
        self.stored_mask() | self.added_mask
    }

    #[inline]
    fn has_microbiome(self) -> bool {
        self.microbiome_record != u32::MAX
    }

    #[inline]
    fn has_infection(self) -> bool {
        self.infection_record != u32::MAX
    }
}

#[derive(Clone, Copy)]
struct PendingEpochExchange {
    epoch: u64,
    collect_calibration: bool,
    pipelined_generation: Option<usize>,
    /// All workers use the same immutable seeds for a pass. The seeds are independent of
    /// owner identity, claim order and timing.
    profile_phase: crate::engine_v3::profile_reservoir::ProfileExchangePhase,
}

#[derive(Default)]
struct EpochExchangeCompletion {
    profile_elapsed: Duration,
    calibration_elapsed: Duration,
    publish_barrier_elapsed: Duration,
    commit_barrier_elapsed: Duration,
    reduced_cells: u64,
    calibration_collects: u64,
    checksum_delta: u64,
}

#[derive(Debug)]
struct InfectionMechanismTracker {
    enabled: bool,
    mechanism_count: usize,
    counts: Vec<u64>,
    deltas: Vec<i64>,
    dirty_words: Vec<u64>,
}

impl InfectionMechanismTracker {
    fn new(enabled: bool, bacteria_count: usize, mechanism_count: usize) -> Self {
        assert!(mechanism_count <= u64::BITS as usize);
        let cell_count = if enabled {
            bacteria_count
                .checked_mul(mechanism_count)
                .expect("v3 infection mechanism stock size overflowed")
        } else {
            0
        };
        assert!(cell_count <= u32::MAX as usize);
        Self {
            enabled,
            mechanism_count,
            counts: vec![0; cell_count],
            deltas: vec![0; cell_count],
            dirty_words: vec![0; cell_count.div_ceil(u64::BITS as usize)],
        }
    }

    #[inline]
    fn activate(&mut self, bacteria: usize, mask: u64) {
        self.update_mask(bacteria, mask, 1);
    }

    #[inline]
    fn deactivate(&mut self, bacteria: usize, mask: u64) {
        self.update_mask(bacteria, mask, -1);
    }

    #[inline]
    fn transition(&mut self, bacteria: usize, old_mask: u64, new_mask: u64) {
        if !self.enabled || old_mask == new_mask {
            return;
        }
        let changed = old_mask ^ new_mask;
        self.update_mask(bacteria, changed & new_mask, 1);
        self.update_mask(bacteria, changed & old_mask, -1);
    }

    fn update_mask(&mut self, bacteria: usize, mask: u64, change: i64) {
        if !self.enabled || mask == 0 {
            return;
        }
        let valid_mask = if self.mechanism_count == u64::BITS as usize {
            u64::MAX
        } else if self.mechanism_count == 0 {
            0
        } else {
            (1u64 << self.mechanism_count) - 1
        };
        debug_assert_eq!(mask & !valid_mask, 0);
        let mut remaining = mask & valid_mask;
        while remaining != 0 {
            let mechanism = remaining.trailing_zeros() as usize;
            remaining &= remaining - 1;
            let cell = bacteria
                .checked_mul(self.mechanism_count)
                .and_then(|base| base.checked_add(mechanism))
                .expect("v3 infection mechanism cell overflowed");
            debug_assert!(cell < self.counts.len());
            self.counts[cell] = if change > 0 {
                self.counts[cell]
                    .checked_add(change as u64)
                    .expect("v3 infection mechanism stock overflowed")
            } else {
                self.counts[cell]
                    .checked_sub(change.unsigned_abs())
                    .expect("v3 infection mechanism stock underflowed")
            };
            self.deltas[cell] = self.deltas[cell]
                .checked_add(change)
                .expect("v3 infection mechanism delta overflowed");
            self.dirty_words[cell / u64::BITS as usize] |= 1u64 << (cell % u64::BITS as usize);
        }
    }

    fn drain_into(&mut self, output: &mut Vec<MechanismCountDelta>) {
        output.clear();
        if !self.enabled {
            return;
        }
        for word_idx in 0..self.dirty_words.len() {
            let mut dirty = std::mem::take(&mut self.dirty_words[word_idx]);
            while dirty != 0 {
                let bit = dirty.trailing_zeros() as usize;
                dirty &= dirty - 1;
                let cell = word_idx * u64::BITS as usize + bit;
                let change = std::mem::take(&mut self.deltas[cell]);
                if change != 0 {
                    output.push(MechanismCountDelta {
                        cell: cell as u32,
                        change,
                    });
                }
            }
        }
    }

    fn counts(&self) -> &[u64] {
        &self.counts
    }
}

/// Count completed treatment activity snapshot rebuilds per shard at construction, after
/// controls before a run, at run entry and on each pass.
#[cfg(test)]
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct SnapshotRebuildSites {
    constructor_setup: u32,
    post_control_pre_run: u32,
    run_entry: u32,
    per_pass: u32,
}

struct GenotypeShard {
    journeys: Option<Box<journeys::Sampler>>,
    course_by_syndrome: Vec<CourseSummary>,
    planned_courses: planned_courses::Courses,
    sti_summary: Box<sti::Summary>,
    bloodstream_summary: Box<bloodstream::Summary>,
    pathway_summary: pathways::Summary,
    empiric: crate::engine_v3::treatment::empiric::Surveillance,
    joints: bone::Observations,
    cdi: cdi::Study,
    worker_id: usize,
    affinity: CpuAffinity,
    global_start: usize,
    people: usize,
    microbiomes: DenseMicrobiomeStore,
    infections: Vec<InfectionSlab>,
    person_infections: PersonInfectionIndex,
    microbiome_clearance_program: MicrobiomeClearanceProgram,
    microbiome_acquisition_clearance_probabilities: Vec<f64>,
    microbiome_clearance_wheel: MicrobiomeEventWheel,
    microbiome_clearance_initialized: bool,
    microbiome_due_pairs: Vec<MicrobiomeDueEvent>,
    microbiome_resistance_wheel: MicrobiomeEventWheel,
    microbiome_resistance_initialized: bool,
    microbiome_resistance_due_pairs: Vec<MicrobiomeDueEvent>,
    microbiome_dynamic_people: Vec<u32>,
    microbiome_dynamic_scratch: Vec<u32>,
    microbiome_dynamic_words: Vec<u64>,
    microbiome_new_pairs: Vec<u32>,
    #[cfg(feature = "v3-versioned-pair-events")]
    microbiome_resistance_context_by_person: Vec<u32>,
    #[cfg(feature = "v3-versioned-pair-events")]
    microbiome_resistance_dirty_pairs: Vec<u32>,
    hgt_state_scratch: Vec<HgtBacteriaState>,
    hgt_candidate_people_scratch: Vec<u32>,
    hgt_donor_index: Option<HgtDonorIndex>,
    /// While `progress_hgt_uniform` is running, `commit_hgt_transfers` buffers index
    /// transitions to keep donor membership fixed. Direct callers outside the phase
    /// update the index immediately.
    hgt_phase_transaction_open: bool,
    /// Accepted transfers' index transitions in commit order, replayed at
    /// phase end by `flush_hgt_index_updates`.
    hgt_buffered_index_updates: Vec<BufferedHgtIndexUpdate>,
    /// Exclude only carriage bits added during this phase when checking donor membership
    /// at phase start.
    hgt_phase_carriage_raises: HgtPhaseCarriageRaises,
    /// Tests can force geometric inclusion for listed `(path, position)` pairs. The
    /// ordinary selector still maps each position to a person through rank/select on the
    /// donor plane or a dense person index.
    #[cfg(test)]
    hgt_forced_candidate_positions_for_test: Vec<(u32, u32)>,
    /// Tests can deliberately read live masks during candidate selection and donor
    /// checks. This allows same-day retransmission and verifies that the phase-start
    /// snapshot test detects it.
    #[cfg(test)]
    hgt_live_donor_lookup_for_test: bool,
    /// Count candidates rejected by the phase-start donor check.
    #[cfg(test)]
    hgt_candidate_scratch_high_water_for_test: usize,
    /// Capacity high-water of the candidate scratch Vec (structural
    /// accounting only).
    #[cfg(test)]
    hgt_candidate_scratch_capacity_high_water_for_test: usize,
    /// Maximum index updates buffered during one phase, bounded by the number of
    /// transfers.
    #[cfg(test)]
    hgt_buffered_index_high_water_for_test: usize,
    /// Capacity high-water of the buffered-update Vec (structural
    /// accounting only).
    #[cfg(test)]
    hgt_buffered_capacity_high_water_for_test: usize,
    /// High-water of the same-phase carriage-raise set (structural
    /// accounting only).
    #[cfg(test)]
    hgt_carriage_raises_high_water_for_test: usize,
    /// Per-shard test counters for completed treatment activity snapshot rebuilds.
    #[cfg(test)]
    snapshot_rebuild_sites: SnapshotRebuildSites,
    treatments: TreatmentExposureStore,
    /// B20-B22 output-only state. `None` is the exact output-disabled path:
    /// no episode vectors, observations, backpatches, or horizon work.
    clinical_episode_outputs: Option<ClinicalEpisodeOutputTracker>,
    /// Output-only first-change tags and selection-time events for this day.
    schema6_classification_tags: BTreeMap<usize, (u8, bool)>,
    schema6_targeted_starts: BTreeMap<usize, u64>,
    schema6_previous_context: Vec<[u64; 3]>,
    schema6_context_snapshot: Vec<u64>,
    #[cfg(test)]
    schema6_expected_start_tags: Option<Vec<(u8, bool, bool)>>,
    #[cfg(test)]
    schema6_expected_start_epoch: Option<u64>,
    #[cfg(test)]
    schema6_microbiome_start_oracle: ResistanceGenotypeSummary,
    #[cfg(test)]
    schema6_output_oracle: Option<Schema6OutputOracle>,
    #[cfg(test)]
    schema6_denominator_witness: Vec<Schema6DenominatorWitness>,
    #[cfg(test)]
    sepsis_fading_crossings: Vec<(u64, usize, usize, f64, f64)>,
    #[cfg(test)]
    sepsis_testing_observations: Vec<(u64, usize, usize, bool, bool, f64)>,
    microbiome_disruption_input_by_person: Vec<f64>,
    post_infection_evaluations: PostInfectionEvaluationStore,
    case_fatality: super::resistant_case_fatality::CaseFatality,
    age_days_at_anchor_by_person: Vec<i32>,
    age_anchor_day: Option<u64>,
    alive_by_person: Vec<u8>,
    hospitalized_at_activation_by_person: Vec<u8>,
    male_by_person: Vec<u8>,
    death_day_by_person: Vec<u32>,
    death_cause_by_person: Vec<u8>,
    region_living_by_person: Vec<u8>,
    immunodeficient_by_person: Vec<u8>,
    age_transition_scheduler: AgeTransitionScheduler,
    birth_calendar: BirthCalendar,
    birth_scratch: Vec<u32>,
    birth_vaccination_due: Vec<u32>,
    immunodeficiency_scheduler: ImmunodeficiencyScheduler,
    travel_population: TravelPopulation,
    lifecycle_changed_people: Vec<u32>,
    perceived_penicillin_allergy_by_person: Vec<u8>,
    active_infections_by_person: Vec<u8>,
    /// Count records above `INFECTION_EPS` per person across all modelled bacteria.
    /// Discharge eligibility and the H. pylori sepsis co-infection rule use this count
    /// (`ba6e48c:src/rules/mod.rs:2506`, `:2759-2777`). `active_infections_by_person`
    /// counts every occupied record with a positive level.
    /// `active_clinical_infections_by_person` covers only the general clinical reporting
    /// scope.
    active_above_eps_infections_by_person: Vec<u8>,
    active_clinical_infections_by_person: Vec<u8>,
    /// `CurrentStatePersonTracker` maintains per-person reference counts for
    /// S58/S60/S69/B13/B10/S81. Its reportable count mirrors
    /// `active_clinical_infections_by_person` at publication. During `kill_person` each
    /// retirement updates the tracker before the clinical count is cleared in bulk.
    current_state: CurrentStatePersonTracker,
    /// Queue owner-local threshold crossings and replacements until the end of one
    /// bacterium's progression. S81 can then recompute the primary syndrome after the
    /// record borrows end. Discard these transitions after processing.
    syndrome_primary_transition_scratch: Vec<u64>,
    /// Maximum transitions staged for one bacterium in tests. Production memory
    /// accounting uses the retained `Vec` capacity.
    #[cfg(test)]
    syndrome_primary_transition_len_high_water_for_test: usize,
    /// Tests track the largest retained `Vec` capacity after an S81 transition to include
    /// allocator growth in the memory estimate.
    #[cfg(test)]
    syndrome_primary_transition_capacity_high_water_for_test: usize,
    symptomatic_infections_by_person: Vec<u8>,
    identified_infections_by_person: Vec<u8>,
    sepsis_infections_by_person: Vec<u8>,
    severe_symptomatic_infections_by_person: Vec<u8>,
    serious_resistance_infections_by_person: Vec<u8>,
    discharge_blocking_drugs_by_person: Vec<u8>,
    /// Sparse history of `date_last_drug_failure[b_idx]` survives retirement and
    /// replacement. Selection consults it only for the same bacterium above the threshold
    /// and within the configured memory window.
    treatment_failure_history: TreatmentFailureHistory,
    symptomatic_people: usize,
    sepsis_people: usize,
    alive_people: usize,
    unborn_people: usize,
    clinically_infected_people: usize,
    immunodeficient_people: usize,
    symptomatic_records_by_bacteria: Vec<usize>,
    sepsis_records_by_bacteria: Vec<usize>,
    care_dirty_by_person: Vec<u8>,
    care_dirty_people: Vec<u32>,
    treatment_context_dirty_by_person: Vec<u8>,
    treatment_context_dirty_people: Vec<u32>,
    toxicity_dirty_by_person: Vec<u8>,
    toxicity_dirty_people: Vec<u32>,
    treatment_initiation_index: TreatmentInitiationIndex,
    treatment_candidate_scratch: Vec<u32>,
    treatment_score_scratch: Vec<(u8, f64)>,
    treatment_weight_scratch: Vec<f64>,
    treatment_active_scratch: Vec<TreatmentExposure>,
    resistance_exposure_scratch: Vec<ResistanceExposure>,
    microbiome_progression_exposure_scratch: Vec<MicrobiomeProgressionExposure>,
    treatment_infection_scratch: Vec<(u32, u32)>,
    treatment_failure_scratch: Vec<(u8, u32, u32)>,
    treatment_restart_scratch: Vec<(u8, u32, u32)>,
    /// Set only when a failure/abandonment or restart action succeeds in the
    /// current treatment stage. Routine initiation consults this bitmap so a
    /// person receives at most one regimen action per day.
    treatment_forced_action_by_person: Vec<u8>,
    #[cfg(test)]
    forced_selection_toxicity_mask_for_test: Option<u64>,
    #[cfg(test)]
    forced_drug_override_for_test: Option<usize>,
    #[cfg(test)]
    routine_drug_override_for_test: Option<usize>,
    #[cfg(test)]
    routine_start_outcome_for_test: Option<TreatmentStartOutcome>,
    #[cfg(test)]
    treatment_admission_trials_for_test: u64,
    infection_genotypes: ResistanceGenotypeTable,
    microbiome_genotypes: CanonicalMicrobiomeGenotypeTable,
    infection_mechanism_tracker: InfectionMechanismTracker,
    #[cfg(any(test, debug_assertions))]
    pre_rule_mechanism_counts: Vec<u64>,
    infection_summary: ResistanceGenotypeSummary,
    microbiome_summary: ResistanceGenotypeSummary,
    activity_sum_by_bacteria: Vec<f64>,
    max_activity_sum_by_bacteria: Vec<f64>,
    pure_activity_sum_by_bacteria: Vec<f64>,
    max_pure_activity_sum_by_bacteria: Vec<f64>,
    potential_activity_sum_by_bacteria: Vec<f64>,
    max_potential_activity_sum_by_bacteria: Vec<f64>,
    #[cfg(any(test, debug_assertions))]
    identified_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    resistance_tested_records_by_bacteria: Vec<u64>,
    /// Begin-of-day clones of the live testing counters, refreshed at the
    /// same pre-rule boundary as the exchange freeze: the persisted S26 row
    /// for an epoch must equal these, never the post-rule live counters.
    #[cfg(any(test, debug_assertions))]
    pre_rule_testing_identified_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pre_rule_testing_resistance_tested_records_by_bacteria: Vec<u64>,
    #[cfg(any(test, debug_assertions))]
    pre_rule_diagnostic_records: usize,
    immune_clearance: bool,
    steady_state_clearance_replacement: bool,
    acquisition_events: bool,
    #[cfg(test)]
    forced_microbiome_events_for_test: Vec<AcquisitionEvent>,
    #[cfg(test)]
    forced_infection_events_for_test: Vec<AcquisitionEvent>,
    #[cfg(test)]
    acquisition_direct_microbiome_commit_override_for_test: Option<bool>,
    acquisition_decomposition: bool,
    acquisition_cross_group_avx512: bool,
    acquisition_vector_candidates: bool,
    acquisition_native_traversal_avx512: bool,
    acquisition_quad_traversal_avx512: bool,
    acquisition_canonical_group_snapshot: bool,
    acquisition_native_postprocess_avx512: bool,
    acquisition_native_full_evaluation: bool,
    acquisition_stage_timing: bool,
    acquisition_expected_hazard_bacteria: Option<usize>,
    deferred_carrier_reconciliation: bool,
    native_carrier_reconciliation: bool,
    native_carrier_min_records: usize,
    epoch_exchange_lookahead: bool,
    /// Test override for the timing of the annual update. See
    /// `ExchangeModeOverride::ratchet_writer_moved_for_test`.
    #[cfg(test)]
    ratchet_writer_moved_for_test: bool,
    pipelined_partitioned_summary: bool,
    acquisition_clearance_lower_bound: bool,
    microbiome_clearance: bool,
    clinical_progression: bool,
    testing: bool,
    collect_testing_summary: bool,
    hospitalization: bool,
    clearance_scratch: Vec<ClearanceCandidate>,
    /// Queue records that entered the positive lingering band during the level update for
    /// one bacterium. Remove their clinical memberships before processing physical
    /// clearances.
    down_crossed_scratch: Vec<usize>,
    /// Sparse clear hints for septic positive down-crossings. Canonical
    /// retirement/death or an explicit rebound can make a key stale; the
    /// next onset stage resolves ownership and rechecks its current state.
    pending_lingering_sepsis_clears: Vec<(usize, usize)>,
    // B07 joins a brief gap even if a different organism is first to
    // become septic. Keep only recent transitions to zero septic records.
    recent_sepsis_recoveries: BTreeMap<usize, u64>,
    diagnostics: DiagnosticStore,
    ast_followup: late_ast::Followup,
    acquisition_population: AcquisitionPopulation,
    care_population: CarePopulation,
    mortality_population: MortalityPopulation,
    serious_illness: SeriousIllness,
    acute_mortality: AcuteMortalityAccumulator,
    toxicity_mortality: ToxicityMortalityIndex,
    mortality_candidate_scratch: Vec<u32>,
    mortality_death_scratch: Vec<u32>,
    hospital_admission_events: Vec<HospitalAdmissionEvent>,
    hospital_discharge_scratch: Vec<u32>,
    /// Exact pre-rule profile observations for the current day. Official v1
    /// records these before any daily transition, but publishes the resulting
    /// cache only after the day. Keeping a reusable typed journal preserves
    /// that observation boundary without moving the pipelined exchange
    /// barrier onto the start-of-day critical path.
    pre_rule_profile_observations: Vec<ProfileObservation>,
    microbiome_acquisition_events: Vec<AcquisitionEvent>,
    microbiome_acquisition_masks: Vec<u64>,
    microbiome_acquisition_native_scratch: AcquisitionNativeTraversalScratch,
    microbiome_acquisition_on_drug_words: Vec<u64>,
    microbiome_acquisition_summary_preaggregated: bool,
    pending_microbiome_acquisitions: Vec<PendingMicrobiomeAcquisition>,
    infection_acquisition_events: Vec<AcquisitionEvent>,
    acquisition_program: Arc<AcquisitionProgram>,
    acquisition_envelopes: Arc<AcquisitionEnvelopeTable>,
    acquisition_decomposition_bounds: Option<Arc<AcquisitionDecompositionBounds>>,
    profile_exchange: Arc<ProfileReservoirExchange>,
    syndrome_program: Arc<SyndromeAcquisitionProgram>,
    clinical_program: Arc<ClinicalProgressionProgram>,
    testing_program: Arc<TestingProgram>,
    care_program: Arc<CareProgram>,
    treatment_program: Arc<TreatmentProgram>,
    resistance_program: Arc<ResistanceDynamicsProgram>,
    mortality_program: Arc<MortalityProgram>,
    lifecycle_program: Arc<LifecycleProgram>,
    profile_reclaim_stride: usize,
    summary_exchange: Arc<SummaryExchange>,
    daily_summary: WorkerDailySummary,
    daily_summary_exchange: Arc<DailySummaryExchange>,
    regional_resistance_exchange: Arc<RegionalResistanceExchange>,
    #[cfg(feature = "v3-b17-mode-observer")]
    b17_mode_observer: B17ModeWorkerObserver,
    epoch_exchange_barrier: Arc<EpochBarrier>,
    pipelined_epoch_exchange: Arc<PipelinedEpochExchange>,
    program: Arc<V3ScientificProgram>,
}

/// State captured at retirement for stock classification, HGT donor updates and
/// replacement.
struct RetiredInfection {
    person: usize,
    stream: u64,
    any_mask: u64,
    majority_mask: u64,
    was_carrier: bool,
    microbiome_mask: u64,
    syndrome: usize,
    baseline_change: f64,
    response_multiplier: f64,
    clearance_base_log_odds: f64,
    hospital_acquired: bool,
    hospitalized: bool,
    context_class: InfectionContextClassification,
    /// Capture B10 membership before releasing the genotype reference. Any stored lane
    /// with `load_float(any_r) > 0.0` qualifies (v1 `ed0243b4`, simulation.rs:5532). The
    /// clinical flag `context_class.resistant` instead tests raw positivity.
    stored_positive: bool,
}

const SYNDROME_PRIMARY_ACTIVATION_BIT: u64 = 1u64 << 63;

#[inline]
fn pack_syndrome_primary_transition(
    person: usize,
    bacteria: usize,
    syndrome: usize,
    activated: bool,
) -> u64 {
    let person = u32::try_from(person).expect("v3 syndrome primary person index overflow");
    let bacteria = u8::try_from(bacteria).expect("v3 syndrome primary bacteria index overflow");
    let syndrome = u8::try_from(syndrome).expect("v3 syndrome primary syndrome overflow");
    (u64::from(person) << 16)
        | (u64::from(bacteria) << 8)
        | u64::from(syndrome)
        | if activated {
            SYNDROME_PRIMARY_ACTIVATION_BIT
        } else {
            0
        }
}

const NO_FAILURE_HISTORY_ENTRY: u32 = u32::MAX;

/// Preserve `date_last_drug_failure[b_idx]` semantics (rules:1250/:4109/:4187) with one
/// head index per person and a shared arena of (bacterium, day) links. Only a treatment
/// failure writes the history. Clearance and reacquisition preserve it, and death frees
/// the links. Selection requires that bacterium's current level to exceed `INFECTION_EPS`
/// and the failure to lie within the configured memory window.
///
/// The heads use 4 logical bytes per person. The three arena columns use 9 logical bytes
/// per slot and the free list adds 4 bytes per freed slot. Actual heap use follows each
/// `Vec`'s capacity. A dense `people × bacteria × i32` table would use 168 bytes per
/// person, or 840 MB (about 801 MiB) for 5 million people even with no failures. Links
/// are visited newest first and only set mask bits, keeping results deterministic without
/// hashing.
struct TreatmentFailureHistory {
    head_by_person: Vec<u32>,
    entry_next: Vec<u32>,
    entry_bacteria: Vec<u8>,
    entry_day: Vec<i32>,
    free_entries: Vec<u32>,
}

impl TreatmentFailureHistory {
    fn new(people: usize) -> Self {
        Self {
            head_by_person: vec![NO_FAILURE_HISTORY_ENTRY; people],
            entry_next: Vec::new(),
            entry_bacteria: Vec::new(),
            entry_day: Vec::new(),
            free_entries: Vec::new(),
        }
    }

    fn record_failure(&mut self, person: usize, bacteria: usize, day: i32) {
        let mut link = self.head_by_person[person];
        while link != NO_FAILURE_HISTORY_ENTRY {
            let idx = link as usize;
            if self.entry_bacteria[idx] as usize == bacteria {
                self.entry_day[idx] = day;
                return;
            }
            link = self.entry_next[idx];
        }
        let entry = self.free_entries.pop().unwrap_or_else(|| {
            self.entry_next.push(NO_FAILURE_HISTORY_ENTRY);
            self.entry_bacteria.push(0);
            self.entry_day.push(0);
            (self.entry_next.len() - 1) as u32
        });
        let idx = entry as usize;
        self.entry_bacteria[idx] = bacteria as u8;
        self.entry_day[idx] = day;
        self.entry_next[idx] = self.head_by_person[person];
        self.head_by_person[person] = entry;
    }

    #[cfg(test)]
    /// The pair's most recent recorded failure day, or `i32::MIN` when the
    /// pair never failed.
    fn failure_day(&self, person: usize, bacteria: usize) -> i32 {
        let mut link = self.head_by_person[person];
        while link != NO_FAILURE_HISTORY_ENTRY {
            let idx = link as usize;
            if self.entry_bacteria[idx] as usize == bacteria {
                return self.entry_day[idx];
            }
            link = self.entry_next[idx];
        }
        i32::MIN
    }

    fn clear_person(&mut self, person: usize) {
        let mut link =
            std::mem::replace(&mut self.head_by_person[person], NO_FAILURE_HISTORY_ENTRY);
        while link != NO_FAILURE_HISTORY_ENTRY {
            let idx = link as usize;
            let next = self.entry_next[idx];
            self.entry_next[idx] = NO_FAILURE_HISTORY_ENTRY;
            self.entry_day[idx] = i32::MIN;
            self.free_entries.push(link);
            link = next;
        }
    }
}

/// Derive acquisition eligibility from the canonical owner and its level. Generation
/// reads it through `infection_episode_present_predicate` and application checks it
/// directly, so both routes use the same blocking rule.
enum AcquisitionPairClassification {
    /// No record owns the pair: the ordinary fresh transaction applies.
    Fresh,
    /// A retained record at or below `INFECTION_EPS` owns the same episode.
    /// It is clinically inactive but still blocks reacquisition until its
    /// level reaches zero.
    Lingering {
        #[cfg(test)]
        record: usize,
    },
    /// A record strictly above `INFECTION_EPS` owns the pair.
    Active,
}

impl GenotypeShard {
    fn new(
        worker_id: usize,
        global_start: usize,
        global_end: usize,
        affinity: CpuAffinity,
        config: &GenotypeEpochRuntimeConfig,
        program: Arc<V3ScientificProgram>,
        acquisition_program: Arc<AcquisitionProgram>,
        acquisition_envelopes: Arc<AcquisitionEnvelopeTable>,
        profile_exchange: Arc<ProfileReservoirExchange>,
        syndrome_program: Arc<SyndromeAcquisitionProgram>,
        clinical_program: Arc<ClinicalProgressionProgram>,
        testing_program: Arc<TestingProgram>,
        care_program: Arc<CareProgram>,
        treatment_program: Arc<TreatmentProgram>,
        resistance_program: Arc<ResistanceDynamicsProgram>,
        mortality_program: Arc<MortalityProgram>,
        lifecycle_program: Arc<LifecycleProgram>,
        demography_program: Arc<DemographyProgram>,
        summary_exchange: Arc<SummaryExchange>,
        daily_summary_exchange: Arc<DailySummaryExchange>,
        regional_resistance_exchange: Arc<RegionalResistanceExchange>,
        #[cfg(feature = "v3-b17-mode-observer")] b17_mode_observer: Arc<B17ModeObserverExchange>,
        epoch_exchange_barrier: Arc<EpochBarrier>,
        pipelined_epoch_exchange: Arc<PipelinedEpochExchange>,
        exchange_mode_override: Option<ExchangeModeOverride>,
    ) -> Self {
        // Direct shard fixtures can omit the runtime's resolved mode.
        let exchange_mode =
            exchange_mode_override.unwrap_or_else(ExchangeModeOverride::from_environment);
        let people = global_end.saturating_sub(global_start);
        let mut infection_genotypes =
            ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
        infection_genotypes
            .set_infection_context_tracking(summary_exchange.collect_contextual_resistance);
        // Retaining the base resistance summary enables S67 independently of the
        // contextual switches.
        infection_genotypes
            .set_hospitalized_sum_tracking(summary_exchange.persist_resistance_summary);
        infection_genotypes
            .set_genotype_detail_collection(summary_exchange.collect_genotype_detail);
        let mut microbiome_genotypes = CanonicalMicrobiomeGenotypeTable::new(&program);
        let mut microbiomes =
            DenseMicrobiomeStore::new(people, program.bacteria_count(), program.mechanism_count());
        let mut infections = (0..program.bacteria_count())
            .map(|idx| {
                let general = config.clinical_progression
                    && !matches!(
                        BACTERIA_LIST[idx],
                        "helicobacter_pylori" | "mdr_mycobacterium_tuberculosis"
                    );
                InfectionSlab {
                    course_centre: general.then(|| care_program.severe_symptom_level_threshold()),
                    ..InfectionSlab::default()
                }
            })
            .collect::<Vec<_>>();
        let mut acquisition_contexts = Vec::with_capacity(people);
        let mut microbiome_disruption = Vec::with_capacity(people);
        let mut age_days_at_anchor_by_person = Vec::with_capacity(people);
        let mut male_by_person = Vec::with_capacity(people);
        let mut immunodeficient_by_person = Vec::with_capacity(people);
        let mut perceived_penicillin_allergy_by_person = Vec::with_capacity(people);
        let mut region_living_by_person = Vec::with_capacity(people);
        let mut care_contexts = Vec::with_capacity(people);
        let mut initial_hospitalized = Vec::with_capacity(people);
        let mut initial_hospital_days = Vec::with_capacity(people);
        let mut initial_alive = Vec::with_capacity(people);
        let mut hospitalized_at_activation_by_person = Vec::with_capacity(people);
        let mut birth_vaccination_due = Vec::new();
        for local_person in 0..people {
            let global_person = global_start + local_person;
            let draw = splitmix64(global_person as u64 ^ GENOTYPE_SYNTHETIC_STATE_SEED);
            let (
                age_days,
                region,
                hospitalized,
                male,
                immunodeficiency,
                perceived_penicillin_allergy,
                disruption,
                hospital_days,
            ) = match config.initialization {
                GenotypeEpochInitialization::SyntheticStress => {
                    let age_bucket = (draw >> 9) as usize % 6;
                    let age_days = synthetic_age_days(age_bucket, draw);
                    let immunodeficiency = if draw.rotate_left(31) % 20 != 0 {
                        IMMUNODEFICIENCY_NONE
                    } else if unit_f64(splitmix64(draw ^ 0x082E_FA98_EC4E_6C89))
                        < lifecycle_program.chronic_probability(age_days as u32)
                    {
                        IMMUNODEFICIENCY_CHRONIC
                    } else {
                        IMMUNODEFICIENCY_TEMPORARY
                    };
                    (
                        age_days,
                        (draw as usize % 7) as u8,
                        draw.rotate_left(17) % 50 == 0,
                        u8::from(draw.rotate_left(5) & 1 != 0),
                        immunodeficiency,
                        u8::from(draw.rotate_right(7) % 100 < 8),
                        initial_microbiome_disruption(draw),
                        ((draw >> 43) % 30) as u32,
                    )
                }
                GenotypeEpochInitialization::CurrentDemography { seed } => {
                    let person = demography_program.sample(global_person, seed);
                    (
                        person.age_days_at_anchor,
                        person.region_living,
                        person.hospitalized,
                        person.male,
                        person.immunodeficiency,
                        person.perceived_penicillin_allergy,
                        0.0,
                        0,
                    )
                }
            };
            let alive = u8::from(age_days >= 0);
            if age_days == 0
                && matches!(
                    config.initialization,
                    GenotypeEpochInitialization::CurrentDemography { .. }
                )
            {
                birth_vaccination_due.push(
                    local_person
                        .try_into()
                        .expect("v3 birth vaccination person exceeds u32"),
                );
            }
            let active_hospitalized = hospitalized && alive != 0;
            acquisition_contexts.push(AcquisitionPersonContext::from_person_values(
                region,
                region,
                age_days,
                active_hospitalized,
            ));
            microbiome_disruption.push(disruption);
            age_days_at_anchor_by_person.push(age_days);
            male_by_person.push(male);
            immunodeficient_by_person.push(immunodeficiency);
            perceived_penicillin_allergy_by_person.push(perceived_penicillin_allergy);
            region_living_by_person.push(region);
            care_contexts.push(CareAdmissionContext {
                region_living: region,
                has_sepsis: false,
                has_severe_symptomatic_infection: false,
                has_serious_resistance: false,
            });
            initial_hospitalized.push(active_hospitalized);
            initial_hospital_days.push(hospital_days);
            initial_alive.push(alive);
            hospitalized_at_activation_by_person.push(u8::from(hospitalized));
        }
        let mut acquisition_population = AcquisitionPopulation::new(
            global_start,
            acquisition_contexts,
            microbiome_disruption,
            program.bacteria_count(),
            &acquisition_envelopes,
        );
        for (person, &alive) in initial_alive.iter().enumerate() {
            if alive == 0 {
                acquisition_population.set_alive(person, false, &acquisition_envelopes);
            }
        }
        let mut active_infections_by_person = vec![0u8; people];
        let mut active_above_eps_infections_by_person = vec![0u8; people];
        let mut active_clinical_infections_by_person = vec![0u8; people];
        if matches!(
            config.initialization,
            GenotypeEpochInitialization::SyntheticStress
        ) {
            for bacteria_idx in 0..program.bacteria_count() {
                for local_person in 0..people {
                    let draw = splitmix64(
                        (global_start + local_person) as u64
                            ^ (bacteria_idx as u64).rotate_left(41)
                            ^ 0x243F_6A88_85A3_08D3,
                    );
                    acquisition_population.set_vaccinated(
                        bacteria_idx,
                        local_person,
                        draw % 11 == 0,
                    );
                }
            }

            for bacteria_idx in 0..program.bacteria_count() {
                let offset = (bacteria_idx * 7_919) % config.carriage_stride;
                // Under `13e99a3`, bacteria without a microbiome compartment skip
                // carriage seeding but remain eligible for clinical infection seeding
                // below.
                let has_compartment = program.has_microbiome_compartment(bacteria_idx);
                let mut local_person =
                    first_matching_local(global_start, offset, config.carriage_stride);
                while local_person < people {
                    let global_person = global_start + local_person;
                    let draw = splitmix64(
                        global_person as u64
                            ^ (bacteria_idx as u64).rotate_left(23)
                            ^ GENOTYPE_SYNTHETIC_STATE_SEED,
                    );
                    // Restrict seeded bits to host-eligible mechanisms without changing
                    // the draws.
                    let micro_mask =
                        initial_microbiome_mask(draw, bacteria_idx, program.mechanism_count())
                            & program.host_eligible_mechanism_mask(bacteria_idx);
                    debug_assert_eq!(
                        micro_mask & !program.host_eligible_mechanism_mask(bacteria_idx),
                        0,
                        "SyntheticStress seeded a host-ineligible microbiome mechanism"
                    );
                    if has_compartment {
                        let micro_profile =
                            microbiome_genotypes.activate_mask(&program, bacteria_idx, micro_mask);
                        // Pre-seeded `SyntheticStress` carriage has an unknown
                        // acquisition date. Use the missing sentinel because day zero is
                        // valid.
                        microbiomes.insert(
                            local_person,
                            bacteria_idx,
                            micro_mask,
                            micro_profile,
                            MISSING_MICROBIOME_ACQUISITION_DAY,
                            MICROBIOME_EVENT_UNSCHEDULED,
                        );
                        acquisition_population.set_microbiome(bacteria_idx, local_person, true);
                    }
                    let infected = splitmix64(draw ^ 0xA076_1D64_78BD_642F) as usize
                        % config.infection_stride
                        == 0;
                    let any_mask = if infected {
                        (micro_mask
                            | (1u64
                                << ((draw.rotate_left(19) as usize)
                                    % program.mechanism_count().min(64))))
                            & program.host_eligible_mechanism_mask(bacteria_idx)
                    } else {
                        0
                    };
                    debug_assert_eq!(
                        any_mask & !program.host_eligible_mechanism_mask(bacteria_idx),
                        0,
                        "SyntheticStress seeded a host-ineligible infection mechanism"
                    );
                    if infected {
                        acquisition_population.set_infected(bacteria_idx, local_person, true);
                        active_infections_by_person[local_person] =
                            active_infections_by_person[local_person].saturating_add(1);
                        let initial_level = program.bacteria_initial_level()[bacteria_idx];
                        let initial_active = initial_level > INFECTION_EPS;
                        // Both the all-bacteria count and the clinical count require the
                        // initial level to exceed `INFECTION_EPS`.
                        if initial_active {
                            active_above_eps_infections_by_person[local_person] =
                                active_above_eps_infections_by_person[local_person]
                                    .saturating_add(1);
                        }
                        if program.included_in_clinical_population_summary(bacteria_idx)
                            && initial_active
                        {
                            active_clinical_infections_by_person[local_person] =
                                active_clinical_infections_by_person[local_person]
                                    .saturating_add(1);
                        }
                        let syndrome_idx = 1 + (draw as usize % (program.syndrome_count() - 1));
                        let age_growth_idx = infection_growth_age_bucket(
                            age_days_at_anchor_by_person[local_person].max(0) as u32,
                        );
                        let clearance_age_idx =
                            acquisition_population.context(local_person).age_bucket as usize;
                        let immunodeficient = immunodeficient_by_person[local_person] != 0;
                        let host_growth_multiplier = program.bacteria_growth_age_multiplier()
                            [age_growth_idx]
                            * if immunodeficient {
                                program.bacteria_growth_immunodeficiency_multiplier()
                            } else {
                                1.0
                            };
                        let initial_hospitalized =
                            acquisition_population.context(local_person).in_hospital;
                        let profile = infection_genotypes.register_new_infection_mask(
                            &program,
                            bacteria_idx,
                            any_mask,
                            initial_active,
                            InfectionProfileContext {
                                hospital_acquired: initial_hospitalized,
                                hospitalized: initial_hospitalized,
                            },
                        );
                        let has_any_resistance =
                            infection_genotypes.profile_has_any_positive(bacteria_idx, profile);
                        let baseline_change = program.bacteria_base_growth()[bacteria_idx]
                            * host_growth_multiplier
                            * program.syndrome_growth_multiplier()[syndrome_idx];
                        let clearance_base_log_odds = program.clearance_base_log_odds()
                            + program.clearance_bacteria_log_odds_adjustment()[bacteria_idx]
                            + program.clearance_age_log_odds_by_age_bucket()[clearance_age_idx]
                            + if immunodeficient {
                                program.clearance_immunodeficient_log_odds_adjustment()
                            } else {
                                0.0
                            };
                        let clearance_duration_days =
                            ((draw >> 47) % 17).min((draw.rotate_left(19) >> 47) % 17) as u16;
                        infections[bacteria_idx].push(
                            local_person as u32,
                            splitmix64(draw ^ 0x8EBC_6AF0_9C88_C6E3),
                            any_mask,
                            any_mask,
                            profile,
                            syndrome_idx as u8,
                            initial_level,
                            baseline_change,
                            program.drug_activity_to_bacteria_level_multiplier(),
                            0,
                            clearance_base_log_odds,
                            clearance_duration_days,
                            acquisition_population.context(local_person).in_hospital,
                            has_any_resistance,
                            // Seed carriage exactly when the bacterium has a microbiome
                            // compartment.
                            has_compartment,
                        );
                    }

                    local_person += config.carriage_stride;
                }
            }
        }

        let mut person_infections = PersonInfectionIndex::new(people);
        for (bacteria_idx, infection) in infections.iter_mut().enumerate() {
            for record in 0..infection.len() {
                let person = infection.person[record] as usize;
                let link = person_infections.insert(person, bacteria_idx, record);
                infection.person_link[record] = link;
            }
        }

        let mut treatments = TreatmentExposureStore::new(people);
        let active_drugs = config
            .active_drugs_per_treatment
            .min(program.drug_count())
            .min(3);
        for infection in &infections {
            for infection_idx in 0..infection.len() {
                let local_person = infection.person[infection_idx] as usize;
                if treatments.on_any_current_drug(local_person) {
                    continue;
                }
                let draw = splitmix64(
                    infection.stream[infection_idx]
                        ^ (global_start + local_person) as u64
                        ^ 0x94D0_49BB_1331_11EB,
                );
                if draw as usize % config.treatment_infection_stride != 0 {
                    continue;
                }
                for slot in 0..active_drugs {
                    let mut drug_idx = ((draw.rotate_left((slot * 13 % 63) as u32) as usize)
                        + slot * 17)
                        % program.drug_count();
                    while !treatment_program.prescribable(drug_idx)
                        || treatments.has_current_drug(local_person, drug_idx)
                    {
                        drug_idx = (drug_idx + 1) % program.drug_count();
                    }
                    let level_bits = (draw.rotate_right((slot * 11 % 63) as u32) & 0xFFFF) as f64;
                    let _ = treatments.start(
                        local_person,
                        drug_idx,
                        0,
                        0.25 + level_bits * (1.75 / 65_535.0),
                    );
                }
            }
        }
        for (bacteria, infection) in infections.iter_mut().enumerate() {
            for record in 0..infection.len() {
                let person = infection.person[record] as usize;
                if !treatments.on_any_current_drug(person) {
                    continue;
                }
                let response_draw = splitmix64(
                    infection.stream[record]
                        ^ (bacteria as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                        ^ 0x8EBC_6AF0_9C88_C6E3,
                );
                let response_multiplier = treatment_program.response_multiplier(
                    program.drug_activity_to_bacteria_level_multiplier(),
                    response_draw,
                );
                infection.course[record].treatment_drugs = treatments.current_mask(person);
                infection.mark_treatment_course(
                    record,
                    infection.level[record],
                    response_multiplier,
                );
            }
        }

        let bacteria_count = program.bacteria_count();
        let mut discharge_blocking_drugs_by_person = vec![0u8; people];
        for person in 0..people {
            discharge_blocking_drugs_by_person[person] = u8::from(
                treatments
                    .active_records_for_person(person)
                    .any(|exposure| {
                        exposure.is_current()
                            && care_program.discharge_blocking_drug(exposure.drug as usize)
                    }),
            );
        }
        let care_population = CarePopulation::new(
            global_start,
            &care_contexts,
            &age_days_at_anchor_by_person,
            &initial_alive,
            &initial_hospitalized,
            &initial_hospital_days,
            &care_program,
        );
        let travel_population = TravelPopulation::new(
            global_start,
            region_living_by_person.clone(),
            region_living_by_person.clone(),
            vec![0; people],
            &initial_alive,
            &initial_hospitalized,
        );
        let mortality_contexts = (0..people)
            .map(|person| BackgroundMortalityContext {
                region: region_living_by_person[person],
                male: male_by_person[person] != 0,
                immunodeficient: immunodeficient_by_person[person] != 0,
                hospitalized: care_population.is_hospitalized(person),
            })
            .collect::<Vec<_>>();
        let mortality_population = MortalityPopulation::new(
            global_start,
            age_days_at_anchor_by_person.clone(),
            mortality_contexts,
            &initial_alive,
        );
        let treatment_contexts = (0..people)
            .map(|person| TreatmentInitiationContext {
                region_living: region_living_by_person[person],
                availability_region: treatment_availability_region(
                    region_living_by_person[person],
                    region_living_by_person[person],
                ),
                symptomatic_infection_present: false,
                nonsevere_community: false,
                has_identified_symptomatic_infection: false,
                has_sepsis: false,
                hospitalized: care_population.is_hospitalized(person),
                immunodeficient: immunodeficient_by_person[person] != 0,
                current_drug_count: treatments.current_count(person),
                dominant_syndrome_class: treatment_program
                    .dominant_syndrome_class(ActiveSyndromeSet::default()),
            })
            .collect::<Vec<_>>();
        let mut treatment_initiation_index =
            TreatmentInitiationIndex::new(global_start, &treatment_contexts);
        for (person, &alive) in initial_alive.iter().enumerate() {
            if alive == 0 {
                treatment_initiation_index.remove_person(person);
            }
        }
        let post_infection_evaluations =
            PostInfectionEvaluationStore::new(people, treatment_program.drug_evaluation_days());
        let microbiome_clearance_program = MicrobiomeClearanceProgram::new(
            program.bacteria_microbiome_clearance_base_log_odds(),
            program.carriage_duration_log_odds_coefficient(),
            program.carriage_duration_max_log_odds_effect(),
        );
        let microbiome_acquisition_clearance_probabilities = (0..bacteria_count)
            .map(|bacteria| microbiome_clearance_program.probability(bacteria, 0, 0))
            .collect();
        let alive_people = initial_alive.iter().map(|&alive| alive as usize).sum();
        let unborn_people = people - alive_people;
        let clinically_infected_people = active_clinical_infections_by_person
            .iter()
            .filter(|&&count| count != 0)
            .count();
        let immunodeficient_people = immunodeficient_by_person
            .iter()
            .zip(&initial_alive)
            .filter(|&(state, alive)| *state != IMMUNODEFICIENCY_NONE && *alive != 0)
            .count();
        let mut infection_mechanism_tracker = InfectionMechanismTracker::new(
            summary_exchange.collect_genotype_detail,
            bacteria_count,
            program.mechanism_count(),
        );
        for (bacteria, infection) in infections.iter().enumerate() {
            for record in 0..infection.len() {
                if infection.level[record] > INFECTION_EPS {
                    infection_mechanism_tracker.activate(bacteria, infection.any_mask[record]);
                }
            }
        }
        // HGT requires the transition-maintained donor index. `AMR_V3_HGT_DONOR_FRONTIER`
        // selects how to sample candidates. Reject the retired index-off setting because
        // silently disabling HGT would change the model.
        if hgt_donor_index_retired_override() {
            panic!(
                "AMR_V3_HGT_DONOR_INDEX=0 is no longer supported: the transition-maintained \
                 HGT donor authority is required whenever HGT runs; AMR_V3_HGT_DONOR_FRONTIER \
                 selects only the candidate-sampling route"
            );
        }
        let hgt_donor_index = Some({
            let indexed_pairs = resistance_program
                .hgt_envelope_paths()
                .iter()
                .map(|path| (path.donor_bacteria as usize, path.mechanism as usize));
            let mut index = HgtDonorIndex::new(
                people,
                bacteria_count,
                program.mechanism_count(),
                indexed_pairs,
            );
            for person in 0..people {
                let mut bacteria_mask = microbiomes.bacteria_mask(person);
                while bacteria_mask != 0 {
                    let bacteria = bacteria_mask.trailing_zeros() as usize;
                    bacteria_mask &= bacteria_mask - 1;
                    index.transition_microbiome(
                        person,
                        bacteria,
                        0,
                        microbiomes.mask(person, bacteria),
                        false,
                    );
                }
            }
            for (bacteria, infection) in infections.iter().enumerate() {
                for record in 0..infection.len() {
                    let person = infection.person[record] as usize;
                    let microbiome_present = microbiomes.contains(person, bacteria);
                    let microbiome_mask = if microbiome_present {
                        microbiomes.mask(person, bacteria)
                    } else {
                        0
                    };
                    index.transition_infection(
                        person,
                        bacteria,
                        0,
                        infection.any_mask[record],
                        microbiome_mask,
                    );
                }
            }
            index
        });
        let acquisition_quad_traversal_avx512 =
            std::env::var("AMR_V3_ACQUISITION_QUAD_TRAVERSAL_AVX512")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true)
                && cross_group_geometric_avx512_available();
        let acquisition_canonical_group_snapshot =
            std::env::var("AMR_V3_ACQUISITION_CANONICAL_GROUP_SNAPSHOT")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true)
                && acquisition_quad_traversal_avx512;
        let deferred_carrier_reconciliation = daily_summary_exchange.tracks_infection_context()
            && deferred_carrier_reconciliation_enabled();
        let native_carrier_reconciliation = deferred_carrier_reconciliation
            && native_carrier_reconciliation_enabled()
            && native_carrier_reconciliation_available();
        let shard = Self {
            worker_id,
            affinity,
            global_start,
            people,
            microbiomes,
            infections,
            person_infections,
            microbiome_clearance_program,
            microbiome_acquisition_clearance_probabilities,
            microbiome_clearance_wheel: MicrobiomeEventWheel::new(),
            microbiome_clearance_initialized: false,
            microbiome_due_pairs: Vec::new(),
            microbiome_resistance_wheel: MicrobiomeEventWheel::new(),
            microbiome_resistance_initialized: false,
            microbiome_resistance_due_pairs: Vec::new(),
            microbiome_dynamic_people: Vec::new(),
            microbiome_dynamic_scratch: Vec::new(),
            microbiome_dynamic_words: vec![0; people.div_ceil(u64::BITS as usize)],
            microbiome_new_pairs: Vec::new(),
            #[cfg(feature = "v3-versioned-pair-events")]
            microbiome_resistance_context_by_person: vec![
                MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED;
                people
            ],
            #[cfg(feature = "v3-versioned-pair-events")]
            microbiome_resistance_dirty_pairs: Vec::new(),
            hgt_state_scratch: Vec::new(),
            hgt_candidate_people_scratch: Vec::new(),
            hgt_donor_index,
            hgt_phase_transaction_open: false,
            hgt_buffered_index_updates: Vec::new(),
            hgt_phase_carriage_raises: HgtPhaseCarriageRaises::new(),
            #[cfg(test)]
            hgt_forced_candidate_positions_for_test: Vec::new(),
            #[cfg(test)]
            hgt_live_donor_lookup_for_test: false,
            #[cfg(test)]
            hgt_candidate_scratch_high_water_for_test: 0,
            #[cfg(test)]
            hgt_candidate_scratch_capacity_high_water_for_test: 0,
            #[cfg(test)]
            hgt_buffered_index_high_water_for_test: 0,
            #[cfg(test)]
            hgt_buffered_capacity_high_water_for_test: 0,
            #[cfg(test)]
            hgt_carriage_raises_high_water_for_test: 0,
            #[cfg(test)]
            snapshot_rebuild_sites: SnapshotRebuildSites::default(),
            treatments,
            planned_courses: Default::default(),
            sti_summary: Default::default(),
            bloodstream_summary: Default::default(),
            pathway_summary: Default::default(),
            empiric: Default::default(),
            joints: Default::default(),
            cdi: Default::default(),
            course_by_syndrome: vec![CourseSummary::default(); V1_OUTPUT_SYNDROME_COUNT + 1],
            journeys: None,
            clinical_episode_outputs: None,
            schema6_classification_tags: BTreeMap::new(),
            schema6_targeted_starts: BTreeMap::new(),
            schema6_previous_context: vec![[0; 3]; program.pair_count()],
            schema6_context_snapshot: vec![0; bacteria_count * 6],
            #[cfg(test)]
            schema6_expected_start_tags: None,
            #[cfg(test)]
            schema6_expected_start_epoch: None,
            #[cfg(test)]
            schema6_microbiome_start_oracle: ResistanceGenotypeSummary::new(
                bacteria_count,
                program.drug_count(),
            ),
            #[cfg(test)]
            schema6_output_oracle: None,
            #[cfg(test)]
            schema6_denominator_witness: Vec::new(),
            #[cfg(test)]
            sepsis_fading_crossings: Vec::new(),
            #[cfg(test)]
            sepsis_testing_observations: Vec::new(),
            microbiome_disruption_input_by_person: vec![0.0; people],
            post_infection_evaluations,
            case_fatality: super::resistant_case_fatality::CaseFatality::new(),
            age_days_at_anchor_by_person,
            age_anchor_day: None,
            alive_by_person: initial_alive,
            hospitalized_at_activation_by_person,
            male_by_person,
            death_day_by_person: vec![u32::MAX; people],
            death_cause_by_person: vec![0; people],
            region_living_by_person,
            immunodeficient_by_person,
            age_transition_scheduler: AgeTransitionScheduler::new(people),
            birth_calendar: BirthCalendar::new(),
            birth_scratch: Vec::new(),
            birth_vaccination_due,
            immunodeficiency_scheduler: ImmunodeficiencyScheduler::new(global_start, people),
            travel_population,
            lifecycle_changed_people: Vec::new(),
            perceived_penicillin_allergy_by_person,
            active_infections_by_person,
            active_above_eps_infections_by_person,
            active_clinical_infections_by_person,
            current_state: CurrentStatePersonTracker::new(people),
            syndrome_primary_transition_scratch: Vec::new(),
            #[cfg(test)]
            syndrome_primary_transition_len_high_water_for_test: 0,
            #[cfg(test)]
            syndrome_primary_transition_capacity_high_water_for_test: 0,
            symptomatic_infections_by_person: vec![0; people],
            identified_infections_by_person: vec![0; people],
            sepsis_infections_by_person: vec![0; people],
            severe_symptomatic_infections_by_person: vec![0; people],
            serious_resistance_infections_by_person: vec![0; people],
            discharge_blocking_drugs_by_person,
            treatment_failure_history: TreatmentFailureHistory::new(people),
            symptomatic_people: 0,
            sepsis_people: 0,
            alive_people,
            unborn_people,
            clinically_infected_people,
            immunodeficient_people,
            symptomatic_records_by_bacteria: vec![0; bacteria_count],
            sepsis_records_by_bacteria: vec![0; bacteria_count],
            care_dirty_by_person: vec![0; people],
            care_dirty_people: Vec::new(),
            treatment_context_dirty_by_person: vec![0; people],
            treatment_context_dirty_people: Vec::new(),
            toxicity_dirty_by_person: vec![0; people],
            toxicity_dirty_people: Vec::new(),
            treatment_initiation_index,
            treatment_candidate_scratch: Vec::new(),
            treatment_score_scratch: Vec::new(),
            treatment_weight_scratch: Vec::new(),
            treatment_active_scratch: Vec::new(),
            resistance_exposure_scratch: Vec::new(),
            microbiome_progression_exposure_scratch: Vec::new(),
            treatment_infection_scratch: Vec::new(),
            treatment_failure_scratch: Vec::new(),
            treatment_restart_scratch: Vec::new(),
            treatment_forced_action_by_person: vec![0; people],
            #[cfg(test)]
            forced_selection_toxicity_mask_for_test: None,
            #[cfg(test)]
            forced_drug_override_for_test: None,
            #[cfg(test)]
            routine_drug_override_for_test: None,
            #[cfg(test)]
            routine_start_outcome_for_test: None,
            #[cfg(test)]
            treatment_admission_trials_for_test: 0,
            infection_genotypes,
            microbiome_genotypes,
            infection_mechanism_tracker,
            #[cfg(any(test, debug_assertions))]
            pre_rule_mechanism_counts: vec![
                0;
                usize::from(summary_exchange.collect_genotype_detail)
                    * bacteria_count
                    * program.mechanism_count()
            ],
            infection_summary: ResistanceGenotypeSummary::new_with_detail(
                bacteria_count,
                program.drug_count(),
                summary_exchange.collect_genotype_detail,
            ),
            microbiome_summary: ResistanceGenotypeSummary::new_with_detail(
                bacteria_count,
                program.drug_count(),
                summary_exchange.collect_genotype_detail,
            ),
            activity_sum_by_bacteria: vec![0.0; bacteria_count],
            max_activity_sum_by_bacteria: vec![0.0; bacteria_count],
            pure_activity_sum_by_bacteria: vec![0.0; bacteria_count],
            max_pure_activity_sum_by_bacteria: vec![0.0; bacteria_count],
            potential_activity_sum_by_bacteria: vec![0.0; bacteria_count],
            max_potential_activity_sum_by_bacteria: vec![0.0; bacteria_count],
            #[cfg(any(test, debug_assertions))]
            identified_records_by_bacteria: vec![0; bacteria_count],
            #[cfg(any(test, debug_assertions))]
            resistance_tested_records_by_bacteria: vec![0; bacteria_count],
            #[cfg(any(test, debug_assertions))]
            pre_rule_testing_identified_records_by_bacteria: vec![0; bacteria_count],
            #[cfg(any(test, debug_assertions))]
            pre_rule_testing_resistance_tested_records_by_bacteria: vec![0; bacteria_count],
            #[cfg(any(test, debug_assertions))]
            pre_rule_diagnostic_records: 0,
            immune_clearance: config.immune_clearance,
            steady_state_clearance_replacement: config.steady_state_clearance_replacement,
            acquisition_events: config.acquisition_events,
            #[cfg(test)]
            forced_microbiome_events_for_test: Vec::new(),
            #[cfg(test)]
            forced_infection_events_for_test: Vec::new(),
            #[cfg(test)]
            acquisition_direct_microbiome_commit_override_for_test: None,
            acquisition_decomposition: std::env::var("AMR_V3_ACQUISITION_DECOMPOSITION")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true),
            acquisition_cross_group_avx512: std::env::var("AMR_V3_ACQUISITION_CROSS_GROUP_AVX512")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true)
                && cross_group_geometric_avx512_available(),
            acquisition_vector_candidates: std::env::var("AMR_V3_ACQUISITION_VECTOR_CANDIDATES")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(true)
                && cross_group_geometric_avx512_available(),
            acquisition_native_traversal_avx512: std::env::var(
                "AMR_V3_ACQUISITION_NATIVE_TRAVERSAL_AVX512",
            )
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true)
                && cross_group_geometric_avx512_available(),
            acquisition_quad_traversal_avx512,
            acquisition_canonical_group_snapshot,
            acquisition_native_postprocess_avx512: std::env::var(
                "AMR_V3_ACQUISITION_NATIVE_POSTPROCESS_AVX512",
            )
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true)
                && cross_group_geometric_avx512_available(),
            acquisition_native_full_evaluation: cfg!(
                feature = "v3-native-full-acquisition-evaluation"
            ) && std::env::var(
                "AMR_V3_ACQUISITION_NATIVE_FULL_EVALUATION",
            )
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true)
                && cross_group_geometric_avx512_available(),
            acquisition_stage_timing: std::env::var("AMR_V3_ACQUISITION_STAGE_TIMING")
                .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
                .unwrap_or(false),
            acquisition_expected_hazard_bacteria: acquisition_expected_hazard_bacteria(
                bacteria_count,
            ),
            deferred_carrier_reconciliation,
            native_carrier_reconciliation,
            native_carrier_min_records: native_carrier_reconciliation_min_records(),
            epoch_exchange_lookahead: exchange_mode.lookahead,
            #[cfg(test)]
            ratchet_writer_moved_for_test: exchange_mode.ratchet_writer_moved_for_test,
            pipelined_partitioned_summary: exchange_mode.partitioned_summary,
            acquisition_clearance_lower_bound: std::env::var(
                "AMR_V3_ACQUISITION_CLEARANCE_LOWER_BOUND",
            )
            .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
            .unwrap_or(true)
                && program.antibiotic_clearance_log_odds_per_unit_activity() >= 0.0,
            microbiome_clearance: config.microbiome_clearance,
            clinical_progression: config.clinical_progression,
            testing: config.testing,
            collect_testing_summary: testing_summary_collection_enabled(),
            hospitalization: config.hospitalization,
            clearance_scratch: Vec::new(),
            down_crossed_scratch: Vec::new(),
            pending_lingering_sepsis_clears: Vec::new(),
            recent_sepsis_recoveries: BTreeMap::new(),
            diagnostics: DiagnosticStore::default(),
            ast_followup: late_ast::Followup::default(),
            acquisition_population,
            care_population,
            mortality_population,
            serious_illness: SeriousIllness::default(),
            acute_mortality: AcuteMortalityAccumulator::new(people),
            toxicity_mortality: ToxicityMortalityIndex::new(global_start, people),
            mortality_candidate_scratch: Vec::new(),
            mortality_death_scratch: Vec::new(),
            hospital_admission_events: Vec::new(),
            hospital_discharge_scratch: Vec::new(),
            pre_rule_profile_observations: Vec::new(),
            microbiome_acquisition_events: Vec::new(),
            microbiome_acquisition_masks: Vec::new(),
            microbiome_acquisition_native_scratch: AcquisitionNativeTraversalScratch::default(),
            microbiome_acquisition_on_drug_words: vec![0; people.div_ceil(64)],
            microbiome_acquisition_summary_preaggregated: false,
            pending_microbiome_acquisitions: Vec::new(),
            infection_acquisition_events: Vec::new(),
            acquisition_program,
            acquisition_envelopes,
            acquisition_decomposition_bounds: None,
            profile_exchange,
            syndrome_program,
            clinical_program,
            testing_program,
            care_program,
            treatment_program,
            resistance_program,
            mortality_program,
            lifecycle_program,
            profile_reclaim_stride: config.profile_reclaim_stride,
            summary_exchange,
            daily_summary: WorkerDailySummary::new(
                DailySummaryLayout::new(bacteria_count),
                people,
                daily_summary_bacteria_mask(&program),
            ),
            daily_summary_exchange,
            regional_resistance_exchange,
            #[cfg(feature = "v3-b17-mode-observer")]
            b17_mode_observer: B17ModeWorkerObserver::new(
                people,
                program.bacteria_count(),
                program.drug_count(),
                b17_mode_observer,
            ),
            epoch_exchange_barrier,
            pipelined_epoch_exchange,
            program,
        };
        // Before reservoir synchronization, stock seeding or pre-rule observations, clear
        // any host-ineligible bits from the initial infection and microbiome records.
        // Update the tracker and donor index seeded from those masks as well. Valid
        // initial states pass through unchanged.
        let mut shard = shard;
        shard.repair_initial_stored_state();
        shard.seed_infection_context_stocks();
        // Seed the current-state stocks once from the same repaired state.
        shard.seed_current_state_stocks();
        shard
    }

    fn initialization_census(&self, seed: u64) -> CurrentDemographyInitializationCensus {
        let people = self.age_days_at_anchor_by_person.len();
        let mut census = CurrentDemographyInitializationCensus::empty(people, seed);
        for person in 0..people {
            census.observe_person(
                self.age_days_at_anchor_by_person[person],
                self.region_living_by_person[person],
                self.male_by_person[person],
                self.perceived_penicillin_allergy_by_person[person],
                self.hospitalized_at_activation_by_person[person] != 0,
                self.immunodeficient_by_person[person],
            );
        }
        let mut infection_records = 0u64;
        let mut infection_resistant_records = 0u64;
        for infections in &self.infections {
            assert_eq!(
                infections.any_mask.len(),
                infections.len(),
                "v3 initialization census infection any-mask dimension drift"
            );
            assert_eq!(
                infections.majority_mask.len(),
                infections.len(),
                "v3 initialization census infection majority-mask dimension drift"
            );
            assert_eq!(
                infections.level.len(),
                infections.len(),
                "v3 initialization census infection level dimension drift"
            );
            for record in 0..infections.len() {
                infection_records += 1;
                infection_resistant_records += u64::from(
                    infections.any_mask[record] != 0 || infections.majority_mask[record] != 0,
                );
            }
        }
        let projected_infection_resistant_records =
            self.infection_genotypes.resistant_record_count();
        assert_eq!(
            infection_resistant_records, projected_infection_resistant_records,
            "v3 initialization census infection masks/projections diverged"
        );
        census.infection_nonzero_slots = infection_records;
        census.infection_resistance_nonzero_slots = infection_resistant_records;

        let bacteria_count = self.program.bacteria_count();
        assert!(
            bacteria_count <= u64::BITS as usize,
            "v3 initialization census microbiome dimensions exceed occupancy mask"
        );
        let valid_bacteria_mask = if bacteria_count == u64::BITS as usize {
            u64::MAX
        } else {
            (1u64 << bacteria_count) - 1
        };
        let mut carriage_records = 0u64;
        let mut carriage_resistant_records = 0u64;
        for person in 0..people {
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            assert_eq!(
                bacteria_mask & !valid_bacteria_mask,
                0,
                "v3 initialization census microbiome occupancy mask exceeds model dimensions"
            );
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                carriage_records += 1;
                carriage_resistant_records +=
                    u64::from(self.microbiomes.mask(person, bacteria) != 0);
            }
        }
        assert_eq!(
            carriage_records,
            self.microbiomes.len() as u64,
            "v3 initialization census microbiome occupancy index/length diverged"
        );
        let cached_carriage_resistant_records =
            self.microbiome_genotypes.resistant_record_counts().sum();
        let projected_carriage_resistant_records = self
            .microbiome_genotypes
            .recomputed_resistant_record_count(&self.program);
        assert_eq!(
            carriage_resistant_records, cached_carriage_resistant_records,
            "v3 initialization census microbiome masks/cached projections diverged"
        );
        assert_eq!(
            carriage_resistant_records, projected_carriage_resistant_records,
            "v3 initialization census microbiome masks/recomputed projections diverged"
        );
        census.carriage_nonzero_slots = carriage_records;
        census.carriage_resistance_nonzero_slots = carriage_resistant_records;

        let treatment_mask_records = self
            .treatments
            .current_masks()
            .iter()
            .map(|mask| u64::from(mask.count_ones()))
            .sum::<u64>();
        let treatment_active_records = self.treatments.active_records().count() as u64;
        assert_eq!(
            treatment_mask_records, treatment_active_records,
            "v3 initialization census treatment masks/active records diverged"
        );
        census.treatment_nonzero_slots = treatment_mask_records;

        let people = people as u64;
        let bacteria = bacteria_count as u64;
        let drugs = self.program.drug_count() as u64;
        let bacteria_slots = people
            .checked_mul(bacteria)
            .expect("v3 initialization census bacteria-slot count overflow");
        census.infection_logical_slots_covered = bacteria_slots;
        census.carriage_logical_slots_covered = bacteria_slots;
        census.infection_resistance_logical_slots_covered = bacteria_slots;
        census.carriage_resistance_logical_slots_covered = bacteria_slots;
        census.treatment_logical_slots_covered = people
            .checked_mul(drugs)
            .expect("v3 initialization census treatment-slot count overflow");
        census.assert_complete();
        census
    }

    /// Canonical logical projection of the actual post-constructor shard.
    /// Fixed global-person chunks make the merged digest independent of worker
    /// count and weighted partition boundaries. Replaceable queues, indexes,
    /// caches and scratch are not encoded; their initialized invariants are
    /// checked against the authoritative logical state before projection.
    fn initialization_state_artifact(
        &self,
        total_population: usize,
    ) -> InitializedStateShardArtifact {
        let people = self.people;
        assert_eq!(self.age_days_at_anchor_by_person.len(), people);
        assert_eq!(self.alive_by_person.len(), people);
        assert_eq!(self.hospitalized_at_activation_by_person.len(), people);
        assert_eq!(self.male_by_person.len(), people);
        assert_eq!(self.death_day_by_person.len(), people);
        assert_eq!(self.death_cause_by_person.len(), people);
        assert_eq!(self.region_living_by_person.len(), people);
        assert_eq!(self.immunodeficient_by_person.len(), people);
        assert_eq!(self.perceived_penicillin_allergy_by_person.len(), people);
        assert_eq!(self.microbiome_disruption_input_by_person.len(), people);
        assert_eq!(self.treatments.people(), people);
        assert_eq!(self.person_infections.len(), 0);
        self.person_infections.assert_pristine(people);
        assert!(self.infections.iter().all(|infection| infection.len() == 0));
        assert_eq!(self.microbiomes.len(), 0);
        assert_eq!(self.treatments.active_record_count(), 0);
        assert_eq!(self.post_infection_evaluations.record_count(), 0);
        self.post_infection_evaluations.assert_pristine(people);
        assert_eq!(self.diagnostics.active_records, 0);
        assert!(self.diagnostics.initiated_day.is_empty());
        assert!(self.diagnostics.result_profile.is_empty());
        assert!(self.diagnostics.result_error_mask.is_empty());
        assert!(self.diagnostics.free_slots.is_empty());
        assert_eq!(self.treatment_failure_history.head_by_person.len(), people);
        assert!(self
            .treatment_failure_history
            .head_by_person
            .iter()
            .all(|&head| head == NO_FAILURE_HISTORY_ENTRY));
        assert!(self.treatment_failure_history.entry_next.is_empty());
        assert!(self.treatment_failure_history.entry_bacteria.is_empty());
        assert!(self.treatment_failure_history.entry_day.is_empty());
        assert!(self.treatment_failure_history.free_entries.is_empty());
        assert!(self.age_anchor_day.is_none());
        assert!(!self.microbiome_clearance_initialized);
        self.microbiome_clearance_wheel.assert_pristine();
        assert!(self.microbiome_due_pairs.is_empty());
        assert!(!self.microbiome_resistance_initialized);
        self.microbiome_resistance_wheel.assert_pristine();
        assert!(self.microbiome_resistance_due_pairs.is_empty());
        assert!(self.microbiome_dynamic_people.is_empty());
        assert!(self.microbiome_dynamic_scratch.is_empty());
        assert!(self.microbiome_new_pairs.is_empty());
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            assert_eq!(self.microbiome_resistance_context_by_person.len(), people);
            assert!(self
                .microbiome_resistance_context_by_person
                .iter()
                .all(|&context| context == MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED));
            assert!(self.microbiome_resistance_dirty_pairs.is_empty());
        }
        assert!(self.hgt_state_scratch.is_empty());
        assert!(self.hgt_candidate_people_scratch.is_empty());
        assert!(!self.hgt_phase_transaction_open);
        assert!(self.hgt_buffered_index_updates.is_empty());
        assert_eq!(self.hgt_phase_carriage_raises.len(), 0);
        #[cfg(test)]
        {
            assert!(self.hgt_forced_candidate_positions_for_test.is_empty());
            assert!(!self.hgt_live_donor_lookup_for_test);
            assert_eq!(self.hgt_candidate_scratch_high_water_for_test, 0);
            assert_eq!(self.hgt_candidate_scratch_capacity_high_water_for_test, 0);
            assert_eq!(self.hgt_buffered_index_high_water_for_test, 0);
            assert_eq!(self.hgt_buffered_capacity_high_water_for_test, 0);
            assert_eq!(self.hgt_carriage_raises_high_water_for_test, 0);
            assert_eq!(self.snapshot_rebuild_sites, SnapshotRebuildSites::default());
        }
        assert!(self.clinical_episode_outputs.is_none());
        assert!(self.birth_scratch.is_empty());
        assert!(self.lifecycle_changed_people.is_empty());
        assert!(self.syndrome_primary_transition_scratch.is_empty());
        #[cfg(test)]
        {
            assert_eq!(self.syndrome_primary_transition_len_high_water_for_test, 0);
            assert_eq!(
                self.syndrome_primary_transition_capacity_high_water_for_test,
                0
            );
        }
        assert!(self.pending_microbiome_acquisitions.is_empty());
        assert!(self.infection_acquisition_events.is_empty());
        assert!(self.microbiome_acquisition_events.is_empty());
        self.microbiome_acquisition_native_scratch.assert_pristine();
        assert!(self.pre_rule_profile_observations.is_empty());
        assert!(self.hospital_admission_events.is_empty());
        assert!(self.hospital_discharge_scratch.is_empty());
        assert!(self.mortality_candidate_scratch.is_empty());
        assert!(self.mortality_death_scratch.is_empty());
        assert!(self.clearance_scratch.is_empty());
        assert!(self.down_crossed_scratch.is_empty());
        assert!(self.pending_lingering_sepsis_clears.is_empty());
        assert!(self.care_dirty_people.is_empty());
        assert!(self.treatment_context_dirty_people.is_empty());
        assert!(self.toxicity_dirty_people.is_empty());
        assert!(self.care_dirty_by_person.iter().all(|&dirty| dirty == 0));
        assert!(self
            .treatment_context_dirty_by_person
            .iter()
            .all(|&dirty| dirty == 0));
        assert!(self
            .toxicity_dirty_by_person
            .iter()
            .all(|&dirty| dirty == 0));
        assert!(self.microbiome_dynamic_words.iter().all(|&word| word == 0));
        assert!(self
            .microbiome_acquisition_on_drug_words
            .iter()
            .all(|&word| word == 0));
        assert!(!self.microbiome_acquisition_summary_preaggregated);
        assert!(self.microbiome_acquisition_masks.is_empty());
        assert!(self.treatment_candidate_scratch.is_empty());
        assert!(self.treatment_score_scratch.is_empty());
        assert!(self.treatment_weight_scratch.is_empty());
        assert!(self.treatment_active_scratch.is_empty());
        assert!(self.resistance_exposure_scratch.is_empty());
        assert!(self.microbiome_progression_exposure_scratch.is_empty());
        assert!(self.treatment_infection_scratch.is_empty());
        assert!(self.treatment_failure_scratch.is_empty());
        assert!(self.treatment_restart_scratch.is_empty());
        #[cfg(test)]
        {
            assert!(self.forced_microbiome_events_for_test.is_empty());
            assert!(self.forced_infection_events_for_test.is_empty());
            assert!(self
                .acquisition_direct_microbiome_commit_override_for_test
                .is_none());
            assert!(!self.ratchet_writer_moved_for_test);
        }
        self.age_transition_scheduler.assert_pristine();
        self.birth_calendar.assert_pristine();
        self.immunodeficiency_scheduler.assert_pristine();
        self.travel_population.assert_pristine_current_demography();
        self.care_population
            .assert_pristine_current_demography(&self.age_days_at_anchor_by_person);
        self.mortality_population.assert_pristine();
        self.acute_mortality.assert_pristine();
        self.toxicity_mortality.assert_pristine();
        self.acquisition_population
            .assert_pristine_current_demography(
                self.global_start,
                &self.alive_by_person,
                &self.acquisition_envelopes,
            );
        self.assert_hgt_donor_index_matches_state();
        self.treatment_initiation_index.assert_invariants();
        self.treatments.assert_invariants();
        assert_eq!(self.infection_genotypes.record_count(), 0);
        assert_eq!(self.microbiome_genotypes.active_profile_count(), 0);
        assert!(self
            .microbiome_genotypes
            .resistant_record_counts()
            .all(|count| count == 0));
        assert!(self
            .infection_mechanism_tracker
            .counts()
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .active_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .active_above_eps_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .active_clinical_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .symptomatic_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .identified_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .sepsis_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .severe_symptomatic_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .serious_resistance_infections_by_person
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .discharge_blocking_drugs_by_person
            .iter()
            .all(|&count| count == 0));
        assert_eq!(self.symptomatic_people, 0);
        assert_eq!(self.sepsis_people, 0);
        assert_eq!(self.clinically_infected_people, 0);
        assert!(self
            .symptomatic_records_by_bacteria
            .iter()
            .all(|&count| count == 0));
        assert!(self
            .sepsis_records_by_bacteria
            .iter()
            .all(|&count| count == 0));
        #[cfg(any(test, debug_assertions))]
        assert!(self
            .pre_rule_mechanism_counts
            .iter()
            .all(|&count| count == 0));
        self.infection_summary.assert_zero();
        self.microbiome_summary.assert_zero();
        for values in [
            &self.activity_sum_by_bacteria,
            &self.max_activity_sum_by_bacteria,
            &self.pure_activity_sum_by_bacteria,
            &self.max_pure_activity_sum_by_bacteria,
            &self.potential_activity_sum_by_bacteria,
            &self.max_potential_activity_sum_by_bacteria,
        ] {
            assert!(values.iter().all(|&value| value == 0.0));
        }
        #[cfg(any(test, debug_assertions))]
        {
            assert!(self
                .identified_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
            assert!(self
                .resistance_tested_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
            assert!(self
                .pre_rule_testing_identified_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
            assert!(self
                .pre_rule_testing_resistance_tested_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
            assert_eq!(self.pre_rule_diagnostic_records, 0);
        }
        assert!(self.collect_testing_summary);
        self.daily_summary.assert_pristine();

        let bacteria_count = self.program.bacteria_count();
        assert!(bacteria_count <= u64::BITS as usize);
        let mut builder =
            InitializedStateShardBuilder::new(self.global_start, people, total_population);
        let mut record = Vec::with_capacity(INITIALIZED_PERSON_RECORD_BYTES);
        for person in 0..people {
            record.clear();
            let global_person = self.global_start + person;
            let age = self.age_days_at_anchor_by_person[person];
            let alive = self.alive_by_person[person];
            let living_region = self.region_living_by_person[person];
            let current_region = self.travel_population.current_region(person);
            let hospitalized = self.care_population.is_hospitalized(person);
            let acquisition = self.acquisition_population.context(person);

            let mut vaccinated_mask = 0u64;
            let mut microbiome_mask = 0u64;
            let mut infection_mask = 0u64;
            for bacteria in 0..bacteria_count {
                vaccinated_mask |=
                    u64::from(self.acquisition_population.is_vaccinated(bacteria, person))
                        << bacteria;
                microbiome_mask |=
                    u64::from(self.acquisition_population.has_microbiome(bacteria, person))
                        << bacteria;
                infection_mask |=
                    u64::from(self.acquisition_population.is_infected(bacteria, person))
                        << bacteria;
            }
            assert_eq!(microbiome_mask, self.microbiomes.bacteria_mask(person));
            assert_eq!(infection_mask, 0);
            assert_eq!(vaccinated_mask, 0);

            record.extend_from_slice(&(global_person as u64).to_be_bytes());
            record.extend_from_slice(&age.to_be_bytes());
            record.extend_from_slice(&[
                alive,
                self.male_by_person[person],
                living_region,
                current_region,
                self.hospitalized_at_activation_by_person[person],
                u8::from(hospitalized),
                self.immunodeficient_by_person[person],
                self.perceived_penicillin_allergy_by_person[person],
                acquisition.region,
                acquisition.age_bucket,
                u8::from(acquisition.in_hospital),
                u8::from(
                    self.birth_vaccination_due
                        .binary_search(&(person as u32))
                        .is_ok(),
                ),
            ]);
            record.extend_from_slice(&self.death_day_by_person[person].to_be_bytes());
            record.push(self.death_cause_by_person[person]);
            record.extend_from_slice(&[0, 0, 0]);
            record.extend_from_slice(&vaccinated_mask.to_be_bytes());
            record.extend_from_slice(&microbiome_mask.to_be_bytes());
            record.extend_from_slice(&infection_mask.to_be_bytes());
            record.extend_from_slice(&self.treatments.current_mask(person).to_be_bytes());
            record.extend_from_slice(
                &self
                    .acquisition_population
                    .disruption(person)
                    .to_bits()
                    .to_be_bytes(),
            );
            record.extend_from_slice(
                &u64::from_be_bytes([
                    self.active_infections_by_person[person],
                    self.active_above_eps_infections_by_person[person],
                    self.active_clinical_infections_by_person[person],
                    self.current_state.reportable_infections(person),
                    self.current_state.resistant_infections(person),
                    self.current_state.primary_syndrome(person),
                    self.symptomatic_infections_by_person[person],
                    self.identified_infections_by_person[person],
                ])
                .to_be_bytes(),
            );
            record.extend_from_slice(
                &u64::from_be_bytes([
                    self.sepsis_infections_by_person[person],
                    self.severe_symptomatic_infections_by_person[person],
                    self.serious_resistance_infections_by_person[person],
                    self.discharge_blocking_drugs_by_person[person],
                    self.treatments.current_count(person),
                    u8::try_from(self.person_infections.records_for_person(person).count())
                        .expect("initialized person infection count exceeds u8"),
                    self.death_cause_by_person[person],
                    u8::from(alive == 0),
                ])
                .to_be_bytes(),
            );
            record.extend_from_slice(
                &self.microbiome_disruption_input_by_person[person]
                    .to_bits()
                    .to_be_bytes(),
            );
            assert_eq!(record.len(), INITIALIZED_PERSON_RECORD_BYTES);
            builder.push(global_person, &record);
        }

        let hgt_donor_memberships = self.hgt_donor_index.as_ref().map_or(0u64, |index| {
            (0..bacteria_count)
                .flat_map(|bacteria| {
                    (0..self.program.mechanism_count())
                        .map(move |mechanism| index.frontier_len(bacteria, mechanism) as u64)
                })
                .sum()
        });
        assert_eq!(hgt_donor_memberships, 0);
        let vaccinated_memberships = self.acquisition_population.vaccinated_counts().sum::<u64>();
        let microbiome_memberships = self.acquisition_population.microbiome_counts().sum::<u64>();
        assert_eq!(vaccinated_memberships, 0);
        assert_eq!(microbiome_memberships, 0);
        let current_state_output_row = self
            .daily_summary_exchange
            .current_state_live_row(self.worker_id);
        assert!(!current_state_output_row.is_empty());
        let current_state_output_sum = current_state_output_row.iter().sum::<u64>();
        let logical_state_counts = vec![
            self.infections
                .iter()
                .map(InfectionSlab::len)
                .sum::<usize>() as u64,
            self.person_infections.len() as u64,
            self.microbiomes.len() as u64,
            self.treatments.active_record_count() as u64,
            self.post_infection_evaluations.record_count() as u64,
            self.diagnostics.active_records as u64,
            self.treatment_failure_history
                .entry_next
                .len()
                .saturating_sub(self.treatment_failure_history.free_entries.len())
                as u64,
            hgt_donor_memberships,
            vaccinated_memberships,
            self.birth_vaccination_due.len() as u64,
            self.care_population.hospitalized_count() as u64,
            self.alive_people as u64,
            self.unborn_people as u64,
            self.immunodeficient_people as u64,
            current_state_output_sum,
        ];
        builder.finish(current_state_output_row, 0, logical_state_counts)
    }

    /// Construction-time stored-state repair (see the call site above): walks
    /// every initial infection record and microbiome record once and applies
    /// the same raw-old-mask repair used at the daily boundaries. Runs after
    /// the tracker and donor index are seeded, so their deltas are corrected
    /// from the actual raw old masks as well. The infection slabs are borrowed
    /// in place (disjoint fields), so there is no per-record slab take/restore
    /// churn; construction remains this single one-time scan.
    fn repair_initial_stored_state(&mut self) {
        let bacteria_count = self.program.bacteria_count();
        for bacteria_idx in 0..bacteria_count {
            for infection_idx in 0..self.infections[bacteria_idx].len() {
                repair_infection_stored_record(
                    &self.program,
                    &mut self.infections[bacteria_idx],
                    infection_idx,
                    bacteria_idx,
                    &mut self.infection_genotypes,
                    &mut self.infection_mechanism_tracker,
                    &mut self.hgt_donor_index,
                    &self.microbiomes,
                    &self.care_population,
                );
            }
        }
        for person in 0..self.people {
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                repair_microbiome_stored_record(
                    &self.program,
                    &mut self.microbiomes,
                    &mut self.microbiome_genotypes,
                    &mut self.hgt_donor_index,
                    &self.acquisition_population,
                    person,
                    bacteria,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    MicrobiomeRepairSchedule::OwnedByCalendarInitialization,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_wheel,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_dirty_pairs,
                );
            }
        }
        debug_assert!(self.initial_stored_state_is_host_valid(bacteria_count));
    }

    #[cfg(any(test, debug_assertions))]
    fn initial_stored_state_is_host_valid(&self, bacteria_count: usize) -> bool {
        for bacteria in 0..bacteria_count {
            let host_mask = self.program.host_eligible_mechanism_mask(bacteria);
            for record in 0..self.infections[bacteria].len() {
                if self.infections[bacteria].any_mask[record] & !host_mask != 0
                    || self.infections[bacteria].majority_mask[record]
                        & !self.infections[bacteria].any_mask[record]
                        != 0
                {
                    return false;
                }
            }
        }
        for person in 0..self.people {
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                if self.microbiomes.mask(person, bacteria)
                    & !self.program.host_eligible_mechanism_mask(bacteria)
                    != 0
                {
                    return false;
                }
            }
        }
        true
    }

    #[cfg(not(any(test, debug_assertions)))]
    fn initial_stored_state_is_host_valid(&self, _bacteria_count: usize) -> bool {
        true
    }

    /// Captures the S63 penicillin-G marker-lane/PBP proxy at the same
    /// begin-of-day boundary as Full. The raw D01 acquisition-context region
    /// is retained, including the `Home` reservoir key; global is derived as
    /// the exact sum of these seven cells by the observer.
    #[cfg(feature = "v3-b17-mode-observer")]
    fn capture_b17_mode_pre_rule_stock(&mut self, pass: usize) {
        if !self.b17_mode_observer.begin_day(pass) {
            return;
        }
        let target = self.b17_mode_observer.target();
        let infections = &self.infections[target.bacteria];
        let mut stock_by_region = [0u64; B17_MODE_OBSERVER_REGION_COUNT];
        for record in 0..infections.len() {
            let raw_resistance = self
                .infection_genotypes
                .profile(target.bacteria, infections.profile[record])[target.drug];
            if !s63_marker_lane_positive(infections.level[record], raw_resistance) {
                continue;
            }
            let person = infections.person[record] as usize;
            let region = self.acquisition_population.context(person).region as usize;
            assert!(
                region < B17_MODE_OBSERVER_REGION_COUNT,
                "B17 observer saw invalid raw D01 region {region}"
            );
            stock_by_region[region] = stock_by_region[region]
                .checked_add(1)
                .expect("B17 observer regional stock overflow");
        }
        self.b17_mode_observer
            .observe_pre_rule_stock(stock_by_region);
    }

    /// Capture the start-of-step S61 carriage summary. Infection resistance,
    /// MIC and mechanism outputs are collected after the day's rules.
    fn capture_pre_rule_calibration_snapshot(&mut self) {
        #[cfg(any(test, debug_assertions))]
        self.pre_rule_mechanism_counts
            .clone_from_slice(self.infection_mechanism_tracker.counts());
        self.microbiome_genotypes
            .collect_stored_summary_into(&self.program, &mut self.microbiome_summary);
    }

    fn capture_post_rule_regional_resistance_snapshot(&mut self) {
        self.infection_genotypes
            .prepare_infection_snapshot(&mut self.infection_summary);
        self.infection_mechanism_tracker
            .drain_into(&mut self.infection_summary.mechanism_deltas);
        let detail = self.infection_summary.collects_detail();
        let mut snapshot = InfectionSnapshot::new(&self.infection_genotypes, detail);
        self.schema6_context_snapshot.fill(0);
        let bacteria_count = self.infections.len();
        let drug_count = self.program.drug_count();
        // SAFETY: this worker exclusively owns its indexed slot until the
        // exchange publication barrier. Reducers and the committer read
        // it only after every worker has arrived.
        let mut regional = if self.regional_resistance_exchange.enabled() {
            let mut slot = unsafe { self.regional_resistance_exchange.slot_mut(self.worker_id) };
            slot.reset();
            Some(slot)
        } else {
            None
        };
        for (bacteria, slab) in self.infections.iter().enumerate() {
            for record in 0..slab.len() {
                if slab.level[record] <= INFECTION_EPS {
                    continue;
                }
                let person = slab.person[record] as usize;
                if self.alive_by_person[person] != 1 {
                    continue;
                }
                let region = usize::from(self.v1_living_output_region(person));
                let hospitalized = self.schema6_classification_tag(person).1;
                let carrier = self.microbiomes.contains(person, bacteria);
                self.schema6_context_snapshot[DailyInfectionContextStock::ActiveAboveEpsInfections
                    as usize
                    * bacteria_count
                    + bacteria] += 1;
                self.schema6_context_snapshot[DailyInfectionContextStock::CarrierInfections
                    as usize
                    * bacteria_count
                    + bacteria] += u64::from(carrier);
                self.schema6_context_snapshot
                    [DailyInfectionContextStock::CurrentlyHospitalizedInfections as usize
                        * bacteria_count
                        + bacteria] += u64::from(hospitalized);
                if let Some(slot) = regional.as_mut() {
                    slot.infected[region * bacteria_count + bacteria] += 1;
                }
                let profile = snapshot.get(bacteria, slab.profile[record]);
                let base = bacteria * drug_count;
                if detail {
                    profile.add_detail(
                        &mut self.infection_summary.mic_sum_by_pair[base..base + drug_count],
                        &mut self.infection_summary.mic_lt2_by_pair[base..base + drug_count],
                    );
                }
                let mut positive_drugs = profile.positive;
                let any_positive = positive_drugs != 0;
                let acquired = slab.clinical_flags[record] & INFECTION_HOSPITAL_ACQUIRED != 0;
                while positive_drugs != 0 {
                    let drug = positive_drugs.trailing_zeros() as usize;
                    positive_drugs &= positive_drugs - 1;
                    let q = u64::from(profile.numerators[drug]);
                    let pair = base + drug;
                    self.infection_summary.sum_q_by_pair[pair] += q;
                    self.infection_summary.positive_by_pair[pair] += 1;
                    if hospitalized {
                        self.infection_summary.hospitalized_positive_by_pair[pair] += 1;
                        self.infection_summary.hospitalized_sum_q_by_pair[pair] += q;
                    }
                    if acquired {
                        self.infection_summary.hospital_acquired_sum_q_by_pair[pair] += q;
                    }
                    if let Some(slot) = regional.as_mut() {
                        let index = (region * bacteria_count + bacteria) * drug_count + drug;
                        slot.add_pair(index, q);
                    }
                }
                self.infection_summary.positive_records_by_bacteria[bacteria] +=
                    u64::from(any_positive);
                self.schema6_context_snapshot[DailyInfectionContextStock::ResistantInfections
                    as usize
                    * bacteria_count
                    + bacteria] += u64::from(any_positive);
                self.schema6_context_snapshot[DailyInfectionContextStock::ResistantCarrierInfections
                    as usize
                    * bacteria_count
                    + bacteria] += u64::from(any_positive && carrier);
                self.schema6_context_snapshot
                    [DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections
                        as usize
                        * bacteria_count
                        + bacteria] += u64::from(any_positive && hospitalized);
            }
        }
        for pair in 0..self.program.pair_count() {
            let values = [
                self.infection_summary.hospital_acquired_sum_q_by_pair[pair],
                self.infection_summary.hospitalized_positive_by_pair[pair],
                self.infection_summary.hospitalized_sum_q_by_pair[pair],
            ];
            let previous = self.schema6_previous_context[pair];
            let delta = |index: usize| {
                i64::try_from(values[index]).expect("output count exceeds i64")
                    - i64::try_from(previous[index]).expect("output count exceeds i64")
            };
            if values != previous
                && (self.summary_exchange.collect_contextual_resistance
                    || self.summary_exchange.persist_resistance_summary)
            {
                self.infection_summary
                    .context_deltas
                    .push(ResistanceContextDelta {
                        pair: pair.try_into().expect("pair exceeds u32"),
                        hospital_acquired_sum_q: delta(0),
                        hospitalized_positive: delta(1),
                        hospitalized_sum_q: delta(2),
                    });
            }
            self.schema6_previous_context[pair] = values;
        }
        #[cfg(test)]
        {
            self.schema6_output_oracle = Some(self.debug_schema6_output());
        }
    }

    /// Freeze the official pre-rule profile observation boundary while
    /// retaining allocation capacity across days. The journal owns region,
    /// care stratum, bacterium, multiplicity, and the sanitized majority mask;
    /// later daily transitions cannot change what this day's cache publication
    /// sees.
    fn capture_pre_rule_profile_observations(&mut self) {
        let mut observations = std::mem::take(&mut self.pre_rule_profile_observations);
        observations.clear();
        observations.extend(self.profile_observations());
        self.pre_rule_profile_observations = observations;
    }

    fn seed_infection_context_stocks(&mut self) {
        // The above-epsilon stock feeds S01 and its carrier subset feeds S24/S25. Seed
        // both even when context details are disabled. The exchange gates only the four
        // detail-only stocks.
        for (bacteria, infection) in self.infections.iter().enumerate() {
            for record in 0..infection.len() {
                let person = infection.person[record] as usize;
                debug_assert_eq!(
                    infection.clinical_flags[record] & INFECTION_CARRIER != 0,
                    self.microbiomes.contains(person, bacteria),
                    "v3 infection carrier flag diverged during stock seeding"
                );
                // S24 in `13e99a3` requires `level > INFECTION_EPS` and uses current care
                // location, resistance and carriage.
                let class = classify_infection_context(
                    infection,
                    record,
                    self.care_population.is_hospitalized(person),
                );
                adjust_infection_context_stocks(
                    &self.daily_summary_exchange,
                    self.worker_id,
                    bacteria,
                    class,
                    true,
                );
            }
        }
    }

    #[inline]
    fn v1_output_region(&self, person: usize) -> u8 {
        resolved_v1_output_region(
            self.travel_population.current_region(person),
            self.region_living_by_person[person],
            self.global_start + person,
        )
    }

    fn schema6_classification_tag(&self, person: usize) -> (u8, bool) {
        self.schema6_classification_tags
            .get(&person)
            .copied()
            .unwrap_or_else(|| {
                (
                    self.v1_output_region(person),
                    self.care_population.is_hospitalized(person),
                )
            })
    }

    fn record_schema6_targeted_start(
        &mut self,
        person: usize,
        context: TreatmentUseContext,
        outcome: TreatmentStartOutcome,
        identified_at_selection: u64,
    ) {
        if self.clinical_episode_outputs.is_none()
            || context != TreatmentUseContext::Targeted
            || outcome != TreatmentStartOutcome::Started
        {
            return;
        }
        let mut mask = 0u64;
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            if identified_at_selection & (1u64 << bacteria) != 0
                && self.infections[bacteria].level[record] > INFECTION_EPS
                && self.infections[bacteria].diagnostic_slot[record] != NO_DIAGNOSTIC_SLOT
            {
                mask |= 1u64 << bacteria;
                // At selection, before any panel can be published later today.
                let inf = &mut self.infections[bacteria];
                let ready = inf.clinical_flags[record] & INFECTION_RESISTANCE_RESULT_READY != 0;
                inf.course[record]
                    .observed
                    .diagnosis
                    .first_targeted_with_result
                    .get_or_insert(ready);
            }
        }
        *self.schema6_targeted_starts.entry(person).or_default() |= mask;
    }

    /// S57 uses the living/home region even while the person is travelling.
    /// Route it through the same checked resolver so production rejects an
    /// invalid value and SyntheticStress's non-production Home/Home fixture
    /// retains its stable identity projection.
    #[inline]
    fn v1_living_output_region(&self, person: usize) -> u8 {
        resolved_v1_output_region(
            Region::Home as u8,
            self.region_living_by_person[person],
            self.global_start + person,
        )
    }

    /// Seed current-state stocks and the per-person tracker once from the constructed
    /// state. Start the tracker at zero so existing updates do not count twice. Keep this
    /// separate from `seed_infection_context_stocks` so tests can reseed context stocks
    /// without adding current-state memberships again.
    fn seed_current_state_stocks(&mut self) {
        self.current_state = CurrentStatePersonTracker::new(self.alive_by_person.len());
        for (bacteria, infection) in self.infections.iter().enumerate() {
            for record in 0..infection.len() {
                if infection.level[record] <= INFECTION_EPS {
                    continue;
                }
                let person = infection.person[record] as usize;
                let mask = self.treatments.current_mask(person);
                current_state::infection_activated(
                    &self.daily_summary_exchange,
                    &mut self.current_state,
                    self.worker_id,
                    person,
                    bacteria,
                    infection.syndrome[record] as usize,
                    self.program
                        .included_in_clinical_population_summary(bacteria),
                    self.infection_genotypes
                        .profile_has_any_stored_positive(bacteria, infection.profile[record]),
                    mask,
                    self.program.drug_count(),
                );
            }
        }
        // S58 seeding — one (person, drug) membership per current mask bit of
        // every alive person. Dead slots keep residual mask bits in the
        // treatment store (suspend does not clear them) and are never reused,
        // so only alive persons seed.
        for person in 0..self.alive_by_person.len() {
            if self.alive_by_person[person] == 1 {
                let primary = self.canonical_primary_syndrome(person, None);
                current_state::set_primary_syndrome(
                    &self.daily_summary_exchange,
                    &mut self.current_state,
                    self.worker_id,
                    person,
                    primary,
                );
                current_state::seed_person_current_mask(
                    &self.daily_summary_exchange,
                    self.worker_id,
                    self.treatments.current_mask(person),
                    self.v1_output_region(person),
                    self.program.drug_count(),
                );
                current_state::seed_person_regional_demography(
                    &self.daily_summary_exchange,
                    self.worker_id,
                    self.v1_output_region(person),
                    self.age_days_at_anchor_by_person[person].max(0) as u32,
                    self.care_population.is_hospitalized(person),
                );
            }
        }
    }

    /// Independently recompute infection-context stocks from the final slabs. The
    /// `13e99a3` predicates use `level > INFECTION_EPS`, current microbiome presence,
    /// current care location and positivity of the current resistance profile.
    /// Recalculate these values before checking the maintained flags. Tests compare the
    /// result with the incremental stocks. Production does not depend on the scan.
    #[cfg(any(test, debug_assertions))]
    fn debug_infection_context_stocks(
        &self,
    ) -> (
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
        Vec<u64>,
    ) {
        let mut active_above_eps = vec![0u64; self.infections.len()];
        let mut carrier = vec![0u64; self.infections.len()];
        let mut currently_hospitalized = vec![0u64; self.infections.len()];
        let mut resistant = vec![0u64; self.infections.len()];
        let mut resistant_carrier = vec![0u64; self.infections.len()];
        let mut resistant_currently_hospitalized = vec![0u64; self.infections.len()];
        let pair_count = self.infections.len() * self.program.drug_count();
        let mut hospital_acquired_sum_q_by_pair = vec![0u64; pair_count];
        let mut hospitalized_positive_by_pair = vec![0u64; pair_count];
        for (bacteria, infection) in self.infections.iter().enumerate() {
            for record in 0..infection.len() {
                let person = infection.person[record] as usize;
                let is_carrier = self.microbiomes.contains(person, bacteria);
                let is_hospital_acquired =
                    infection.clinical_flags[record] & INFECTION_HOSPITAL_ACQUIRED != 0;
                let has_any_resistance = self
                    .infection_genotypes
                    .profile_has_any_positive(bacteria, infection.profile[record]);
                debug_assert_eq!(
                    infection.clinical_flags[record] & INFECTION_ANY_RESISTANCE != 0,
                    has_any_resistance,
                    "v3 infection resistance flag diverged from its profile"
                );
                if self.daily_summary_exchange.tracks_infection_context() {
                    debug_assert_eq!(
                        infection.clinical_flags[record] & INFECTION_CARRIER != 0,
                        is_carrier,
                        "v3 infection carrier flag diverged from microbiome state"
                    );
                }
                let hospitalized = self.care_population.is_hospitalized(person);
                if infection.level[record] > INFECTION_EPS {
                    active_above_eps[bacteria] += 1;
                    carrier[bacteria] += u64::from(is_carrier);
                    currently_hospitalized[bacteria] += u64::from(hospitalized);
                    resistant[bacteria] += u64::from(has_any_resistance);
                    resistant_carrier[bacteria] += u64::from(has_any_resistance && is_carrier);
                    resistant_currently_hospitalized[bacteria] +=
                        u64::from(has_any_resistance && hospitalized);
                    // The pre-rule Full output counts hospital-acquired and currently
                    // hospitalized resistance pairs only at `level > INFECTION_EPS`.
                    // Lingering records contribute to neither.
                    let base = bacteria * self.program.drug_count();
                    for (drug, &value) in self
                        .infection_genotypes
                        .profile(bacteria, infection.profile[record])
                        .iter()
                        .enumerate()
                    {
                        if is_hospital_acquired {
                            hospital_acquired_sum_q_by_pair[base + drug] += u64::from(
                                crate::engine_v3::genotype::current_v1_resistance_numerator(value),
                            );
                        }
                        hospitalized_positive_by_pair[base + drug] +=
                            u64::from(hospitalized && value > 0.0);
                    }
                }
            }
        }
        (
            active_above_eps,
            carrier,
            currently_hospitalized,
            resistant,
            resistant_carrier,
            resistant_currently_hospitalized,
            hospital_acquired_sum_q_by_pair,
            hospitalized_positive_by_pair,
        )
    }

    /// Recompute S58/S60/S69/B13/B10 from the final slabs using v1 `ed0243b4`. Use living
    /// people, above-epsilon records and current treatment masks. B13 uses the general
    /// clinical scope. B10 checks exact stored-u16 positivity across all bacteria. Tests
    /// compare the exchange stocks and committed typed rows with this scan.
    #[cfg(test)]
    fn debug_current_state_stocks(&self, age_delta: u32) -> DebugCurrentStateStocks {
        self.debug_current_state_stocks_with_tags(age_delta, false)
    }

    #[cfg(test)]
    fn debug_current_state_stocks_with_tags(
        &self,
        age_delta: u32,
        schema6: bool,
    ) -> DebugCurrentStateStocks {
        let drug_count = self.program.drug_count();
        let mut stocks = DebugCurrentStateStocks {
            clinically_infected_people: 0,
            on_drug_by_drug: vec![0; drug_count],
            infected_on_drug_by_pair: vec![0; self.infections.len() * drug_count],
            infected_on_any_drug_by_bacteria: vec![0; self.infections.len()],
            infected_and_on_drug_people: 0,
            with_resistance_people: 0,
            infected_people_by_syndrome: vec![0; 10],
            infections_by_bacteria_syndrome: vec![0; self.infections.len() * 10],
            on_drug_by_region_drug: vec![0; 6 * drug_count],
            living_by_region_age: vec![0; 6 * 5],
            hospitalized_by_region: vec![0; 6],
        };
        for person in 0..self.alive_by_person.len() {
            if self.alive_by_person[person] != 1 {
                continue;
            }
            let mask = self.treatments.current_mask(person);
            let (region, hospitalized) = if schema6 {
                self.debug_schema6_start_tag(person)
            } else {
                (
                    self.v1_output_region(person),
                    self.care_population.is_hospitalized(person),
                )
            };
            let output_region = usize::from(region);
            let age = age_at_delta(self.age_days_at_anchor_by_person[person], age_delta);
            let age_group = current_state::v1_output_age_group(age);
            stocks.living_by_region_age[output_region * 5 + age_group] += 1;
            if hospitalized {
                stocks.hospitalized_by_region[output_region] += 1;
            }
            let mut remaining = mask;
            while remaining != 0 {
                let drug = remaining.trailing_zeros() as usize;
                remaining &= remaining - 1;
                stocks.on_drug_by_drug[drug] += 1;
                stocks.on_drug_by_region_drug[output_region * drug_count + drug] += 1;
            }
            let mut reportable = false;
            let mut stored_resistance_positive = false;
            let mut primary_bacteria = usize::MAX;
            let mut primary_syndrome = 0usize;
            for reference in self.person_infections.records_for_person(person) {
                let bacteria = reference.bacteria as usize;
                let record = reference.record as usize;
                if self.infections[bacteria].level[record] <= INFECTION_EPS {
                    continue;
                }
                let syndrome = self.infections[bacteria].syndrome[record] as usize;
                if (1..=10).contains(&syndrome) {
                    stocks.infections_by_bacteria_syndrome[bacteria * 10 + syndrome - 1] += 1;
                    if bacteria < primary_bacteria {
                        primary_bacteria = bacteria;
                        primary_syndrome = syndrome;
                    }
                }
                if mask != 0 {
                    stocks.infected_on_any_drug_by_bacteria[bacteria] += 1;
                    let mut current = mask;
                    while current != 0 {
                        let drug = current.trailing_zeros() as usize;
                        current &= current - 1;
                        stocks.infected_on_drug_by_pair[bacteria * drug_count + drug] += 1;
                    }
                }
                reportable |= self
                    .program
                    .included_in_clinical_population_summary(bacteria);
                stored_resistance_positive |= self
                    .infection_genotypes
                    .profile(bacteria, self.infections[bacteria].profile[record])
                    .iter()
                    .any(|&value| current_v1_resistance_numerator(value) > 0);
            }
            if mask != 0 && reportable {
                stocks.infected_and_on_drug_people += 1;
            }
            if reportable {
                stocks.clinically_infected_people += 1;
            }
            if stored_resistance_positive {
                stocks.with_resistance_people += 1;
            }
            if primary_syndrome != 0 {
                stocks.infected_people_by_syndrome[primary_syndrome - 1] += 1;
            }
        }
        stocks
    }

    #[cfg(test)]
    fn debug_schema6_start_tag(&self, person: usize) -> (u8, bool) {
        match self
            .schema6_expected_start_tags
            .as_ref()
            .map(|tags| tags[person])
        {
            Some((region, hospitalized, true)) => (region, hospitalized),
            Some((_, _, false)) => (self.v1_living_output_region(person), false),
            None => (
                self.v1_output_region(person),
                self.care_population.is_hospitalized(person),
            ),
        }
    }

    #[cfg(test)]
    fn debug_schema6_microbiome(&self) -> ResistanceGenotypeSummary {
        let bacteria_count = self.infections.len();
        let drug_count = self.program.drug_count();
        let mut result = ResistanceGenotypeSummary::new(bacteria_count, drug_count);
        for person in 0..self.people {
            if self.alive_by_person[person] != 1 {
                continue;
            }
            let mut mask = self.microbiomes.bacteria_mask(person);
            while mask != 0 {
                let bacteria = mask.trailing_zeros() as usize;
                mask &= mask - 1;
                let genes = self.microbiomes.mask(person, bacteria);
                let mut positive = false;
                let mut majority = false;
                result.records += 1;
                for drug in 0..drug_count {
                    let raw = self
                        .program
                        .canonical_microbiome_resistance(bacteria, drug, genes)
                        * self.program.max_resistance_level();
                    let q = (raw.clamp(0.0, 1.0) * 65535.0).round() as u64;
                    majority |= raw > 0.0 && raw >= self.program.microbiome_majority_threshold();
                    result.sum_q_by_pair[bacteria * drug_count + drug] += q;
                    result.positive_by_pair[bacteria * drug_count + drug] += u64::from(q != 0);
                    positive |= q != 0;
                }
                result.positive_records_by_bacteria[bacteria] += u64::from(positive);
                result.majority_records_by_bacteria[bacteria] += u64::from(majority);
            }
        }
        for pair in 0..result.sum_by_pair.len() {
            result.sum_by_pair[pair] = result.sum_q_by_pair[pair] as f64 / 65535.0;
        }
        result
    }

    #[cfg(test)]
    fn debug_schema6_output(&self) -> Schema6OutputOracle {
        let bacteria_count = self.infections.len();
        let drug_count = self.program.drug_count();
        let mechanism_count = self.program.mechanism_count();
        let mut result = Schema6OutputOracle {
            current_state: self.debug_current_state_stocks_with_tags(
                self.age_delta_at(self.schema6_expected_start_epoch.unwrap_or(0)),
                true,
            ),
            infection: ResistanceGenotypeSummary::new_with_detail(bacteria_count, drug_count, true),
            microbiome_start: self.schema6_microbiome_start_oracle.clone(),
            microbiome_resistant_post: self.debug_schema6_microbiome().positive_records_by_bacteria,
            context: vec![vec![0; bacteria_count]; 6],
            mechanisms: vec![0; bacteria_count * mechanism_count],
            identified: vec![0; bacteria_count],
            resistance_ready: vec![0; bacteria_count],
        };
        for (bacteria, slab) in self.infections.iter().enumerate() {
            for record in 0..slab.len() {
                let person = slab.person[record] as usize;
                if self.alive_by_person[person] != 1 || !(slab.level[record] > INFECTION_EPS) {
                    continue;
                }
                let hospital = self.debug_schema6_start_tag(person).1;
                let carrier = self.microbiomes.contains(person, bacteria);
                result.context[DailyInfectionContextStock::ActiveAboveEpsInfections as usize]
                    [bacteria] += 1;
                result.context[DailyInfectionContextStock::CarrierInfections as usize][bacteria] +=
                    u64::from(carrier);
                result.context
                    [DailyInfectionContextStock::CurrentlyHospitalizedInfections as usize]
                    [bacteria] += u64::from(hospital);
                result.infection.records += 1;
                result.identified[bacteria] +=
                    u64::from(slab.diagnostic_slot[record] != NO_DIAGNOSTIC_SLOT);
                result.resistance_ready[bacteria] += u64::from(
                    slab.diagnostic_slot[record] != NO_DIAGNOSTIC_SLOT
                        && slab.clinical_flags[record] & INFECTION_RESISTANCE_RESULT_READY != 0,
                );
                let mut any = false;
                for (drug, &raw) in self
                    .infection_genotypes
                    .profile(bacteria, slab.profile[record])
                    .iter()
                    .enumerate()
                {
                    let pair = bacteria * drug_count + drug;
                    let q = (raw.clamp(0.0, 1.0) * 65535.0).round() as u64;
                    let r = q as f64 / 65535.0;
                    let p = self.program.pair_potency()[pair];
                    result.infection.sum_q_by_pair[pair] += q;
                    result.infection.positive_by_pair[pair] += u64::from(q != 0);
                    result.infection.hospitalized_positive_by_pair[pair] +=
                        u64::from(hospital && q != 0);
                    result.infection.hospitalized_sum_q_by_pair[pair] += u64::from(hospital) * q;
                    result.infection.hospital_acquired_sum_q_by_pair[pair] +=
                        u64::from(slab.clinical_flags[record] & INFECTION_HOSPITAL_ACQUIRED != 0)
                            * q;
                    result.infection.mic_sum_by_pair[pair] += if p <= 1e-9 {
                        1e12
                    } else {
                        1.0 / ((1.0 - r).clamp(1e-6, 1.0) * p)
                    };
                    result.infection.mic_lt2_by_pair[pair] +=
                        u64::from(p > 0.5 && r < 1.0 - 0.5 / p);
                    any |= q != 0;
                }
                result.infection.positive_records_by_bacteria[bacteria] += u64::from(any);
                result.context[DailyInfectionContextStock::ResistantInfections as usize]
                    [bacteria] += u64::from(any);
                result.context[DailyInfectionContextStock::ResistantCarrierInfections as usize]
                    [bacteria] += u64::from(any && carrier);
                result.context[DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections
                    as usize][bacteria] += u64::from(any && hospital);
                let mut genes = slab.any_mask[record];
                while genes != 0 {
                    let mechanism = genes.trailing_zeros() as usize;
                    genes &= genes - 1;
                    result.mechanisms[bacteria * mechanism_count + mechanism] += 1;
                }
            }
        }
        for pair in 0..result.infection.sum_by_pair.len() {
            result.infection.sum_by_pair[pair] =
                result.infection.sum_q_by_pair[pair] as f64 / 65535.0;
        }
        result
    }

    /// Independently recompute S67 (`any_r_sum_by_bacteria_drug_hospital`) from the final
    /// slabs. For each above-epsilon record of a currently hospitalized person, sum the
    /// stored `any_r` numerator of each drug lane on the exact u16 grid. The v1
    /// `ed0243b4` rule uses current hospitalization regardless of where acquisition
    /// occurred.
    #[cfg(any(test, debug_assertions))]
    fn debug_hospitalized_sum_q_by_pair(&self) -> Vec<u64> {
        let pair_count = self.infections.len() * self.program.drug_count();
        let mut hospitalized_sum_q_by_pair = vec![0u64; pair_count];
        for (bacteria, infection) in self.infections.iter().enumerate() {
            for record in 0..infection.len() {
                if infection.level[record] <= INFECTION_EPS {
                    continue;
                }
                let person = infection.person[record] as usize;
                if !self.care_population.is_hospitalized(person) {
                    continue;
                }
                let base = bacteria * self.program.drug_count();
                for (drug, &value) in self
                    .infection_genotypes
                    .profile(bacteria, infection.profile[record])
                    .iter()
                    .enumerate()
                {
                    hospitalized_sum_q_by_pair[base + drug] +=
                        u64::from(current_v1_resistance_numerator(value));
                }
            }
        }
        hospitalized_sum_q_by_pair
    }

    #[cfg(any(test, debug_assertions))]
    fn debug_genotype_detail_stocks(
        &self,
    ) -> (Vec<f64>, Vec<u64>, Vec<u64>, Vec<u64>, Vec<u64>, Vec<u64>) {
        let bacteria_count = self.program.bacteria_count();
        let drug_count = self.program.drug_count();
        let mechanism_count = self.program.mechanism_count();
        let pair_count = bacteria_count * drug_count;
        let mut mic_sum = vec![0.0f64; pair_count];
        let mut mic_lt2 = vec![0u64; pair_count];
        let mut mechanism_counts = vec![0u64; bacteria_count * mechanism_count];
        for (bacteria, infection) in self.infections.iter().enumerate() {
            let pair_base = bacteria * drug_count;
            let mechanism_base = bacteria * mechanism_count;
            for record in 0..infection.len() {
                // The v1 output records MIC, any-R and mechanisms only at
                // `level > INFECTION_EPS`. Apply that same threshold when checking the
                // incremental summary.
                if !(infection.level[record] > INFECTION_EPS) {
                    continue;
                }
                let profile = self
                    .infection_genotypes
                    .profile(bacteria, infection.profile[record]);
                for (drug, &any_r) in profile.iter().enumerate() {
                    let potency = self.program.pair_potency()[pair_base + drug];
                    let mic = if potency <= 1.0e-9 {
                        1.0e12
                    } else {
                        1.0 / ((1.0 - any_r).clamp(1.0e-6, 1.0) * potency)
                    };
                    mic_sum[pair_base + drug] += mic;
                    mic_lt2[pair_base + drug] += u64::from(any_r < 1.0 - 0.5 / potency);
                }
                let mut mask = infection.any_mask[record];
                while mask != 0 {
                    let mechanism = mask.trailing_zeros() as usize;
                    mask &= mask - 1;
                    debug_assert!(mechanism < mechanism_count);
                    mechanism_counts[mechanism_base + mechanism] += 1;
                }
            }
        }
        debug_assert_eq!(mechanism_counts, self.infection_mechanism_tracker.counts());

        let majority_threshold = self.program.microbiome_majority_threshold();
        let profile_scale = self.program.max_resistance_level();
        let mut microbiome_resistant = vec![0u64; bacteria_count];
        let mut microbiome_majority = vec![0u64; bacteria_count];
        for person in 0..self.people {
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                let mechanism_mask = self.microbiomes.mask(person, bacteria);
                let mut resistant = false;
                let mut majority = false;
                for drug in 0..drug_count {
                    let value = self.program.canonical_microbiome_resistance(
                        bacteria,
                        drug,
                        mechanism_mask,
                    ) * profile_scale;
                    resistant |= value > 0.0;
                    majority |= value > 0.0 && value >= majority_threshold;
                }
                microbiome_resistant[bacteria] += u64::from(resistant);
                microbiome_majority[bacteria] += u64::from(majority);
            }
        }
        let microbiome_minority = microbiome_resistant
            .iter()
            .zip(&microbiome_majority)
            .map(|(&resistant, &majority)| {
                resistant
                    .checked_sub(majority)
                    .expect("v3 microbiome majority oracle exceeds resistant stock")
            })
            .collect();
        (
            mic_sum,
            mic_lt2,
            mechanism_counts,
            microbiome_resistant,
            microbiome_minority,
            microbiome_majority,
        )
    }

    fn run(&mut self, config: GenotypeEpochRunConfig) -> GenotypeEpochWorkerReport {
        #[cfg(test)]
        self.schema6_denominator_witness.clear();
        assert!(
            self.clinical_episode_outputs.is_none(),
            "clinical episode output state leaked across run boundaries"
        );
        assert!(
            self.infections
                .iter()
                .all(|infection| infection.output_effective_drug_mask.is_none()),
            "infection output activity state leaked across run boundaries"
        );
        assert!(
            !self.treatments.context_tracking_enabled(),
            "treatment output context state leaked across run boundaries"
        );
        if config.calibration_collect_stride != 0 {
            self.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());
            self.treatments.enable_context_tracking();
            for infection in &mut self.infections {
                infection.enable_output_activity_tracking();
            }
        }
        self.age_anchor_day.get_or_insert(config.epoch_start);
        self.mortality_population
            .initialize_timeline(config.epoch_start);
        self.age_transition_scheduler.initialize(
            config.epoch_start,
            &self.age_days_at_anchor_by_person,
            &self.alive_by_person,
        );
        self.birth_calendar
            .initialize(config.epoch_start, &self.age_days_at_anchor_by_person);
        self.immunodeficiency_scheduler.initialize(
            config.epoch_start,
            config.seed ^ 0x4528_21E6_38D0_1377,
            &self.immunodeficient_by_person,
            &self.alive_by_person,
            &self.lifecycle_program,
        );
        self.travel_population.initialize(config.epoch_start);
        if self.microbiome_clearance {
            self.initialize_microbiome_clearance_calendar(config.epoch_start, config.seed);
        }
        self.treatments.rebuild_activity_snapshot();
        #[cfg(test)]
        {
            // Count the completed snapshot rebuild at run entry.
            self.snapshot_rebuild_sites.run_entry += 1;
        }
        self.initialize_microbiome_resistance_calendar(config.epoch_start, config.seed);
        let start = Instant::now();
        let mut mechanism_elapsed = Duration::ZERO;
        let mut hgt_elapsed = Duration::ZERO;
        let mut activity_elapsed = Duration::ZERO;
        let mut progression_elapsed = Duration::ZERO;
        let mut clinical_elapsed = Duration::ZERO;
        let mut treatment_elapsed = Duration::ZERO;
        let mut mortality_elapsed = Duration::ZERO;
        let mut host_age_transition_elapsed = Duration::ZERO;
        let mut birth_elapsed = Duration::ZERO;
        let mut immunodeficiency_elapsed = Duration::ZERO;
        let mut travel_elapsed = Duration::ZERO;
        let mut hospitalization_elapsed = Duration::ZERO;
        let mut acquisition_elapsed = Duration::ZERO;
        let mut acquisition_infection_generation_elapsed = Duration::ZERO;
        let mut acquisition_microbiome_generation_elapsed = Duration::ZERO;
        let mut acquisition_microbiome_evaluation_elapsed = Duration::ZERO;
        let mut acquisition_genotype_activation_elapsed = Duration::ZERO;
        let mut acquisition_pair_commit_elapsed = Duration::ZERO;
        let mut acquisition_infection_application_elapsed = Duration::ZERO;
        let mut profile_exchange_elapsed = Duration::ZERO;
        let mut publish_barrier_elapsed = Duration::ZERO;
        let mut commit_barrier_elapsed = Duration::ZERO;
        let mut exchange_barrier_elapsed = Duration::ZERO;
        let mut calibration_elapsed = Duration::ZERO;
        let mut mechanism_events = 0u64;
        let mut hgt_mechanism_evaluations = 0u64;
        let mut hgt_transfers = 0u64;
        let mut hgt_donor_predicate_rejections = 0u64;
        let mut treatment_cessation_evaluations = 0u64;
        let mut treatment_stops = 0u64;
        let mut treatment_initiation_strata = 0u64;
        let mut treatment_initiation_eligible_people = 0u64;
        let mut treatment_initiation_candidates = 0u64;
        let mut treatment_starts = 0u64;
        let mut treatment_toxicity_inputs = 0u64;
        let mut treatment_toxicity_evaluations = 0u64;
        let mut treatment_toxicity_stops = 0u64;
        let mut treatment_tracking_updates = 0u64;
        let mut treatment_failure_assessments = 0u64;
        let mut treatment_failures = 0u64;
        let mut treatment_failure_switches = 0u64;
        let mut treatment_no_second_line = 0u64;
        let mut treatment_restarts = 0u64;
        let mut post_infection_evaluations = 0u64;
        let mut post_infection_drug_used = 0u64;
        let mut mortality_acute_people = 0u64;
        let mut mortality_toxicity_groups = 0u64;
        let mut mortality_toxicity_candidates = 0u64;
        let mut mortality_background_groups = 0u64;
        let mut mortality_background_envelope_candidates = 0u64;
        let mut mortality_age_transitions = 0u64;
        let mut host_age_transitions = 0u64;
        let mut births = 0u64;
        let mut birth_vaccinations = 0u64;
        let mut birth_vaccination_witness_sum = 0u64;
        let mut birth_vaccination_witness_xor = 0u64;
        let mut deaths_total = 0u64;
        let mut deaths_background = 0u64;
        let mut deaths_sepsis = 0u64;
        let mut deaths_infection_non_sepsis = 0u64;
        let mut deaths_drug_toxicity = 0u64;
        let mut immunodeficiency_transitions = 0u64;
        let mut immunodeficiency_onsets = 0u64;
        let mut immunodeficiency_recoveries = 0u64;
        let mut travel_groups = 0u64;
        let mut travel_departure_candidates = 0u64;
        let mut travel_departures = 0u64;
        let mut travel_returns = 0u64;
        let mut activity_pairs = 0u64;
        let mut activity_deferred_records = 0u64;
        let mut infection_updates = 0u64;
        let mut clearance_candidates = 0u64;
        let mut immune_clearance_events = 0u64;
        let mut mdr_tb_multidrug_bonus_applications = 0u64;
        let mut drug_assisted_infection_clearances = 0u64;
        let mut drug_assisted_carriage_clearance_draws = 0u64;
        let mut drug_assisted_carriage_clearances = 0u64;
        let mut microbiome_acquisition_groups_visited = 0u64;
        let mut microbiome_acquisition_candidates = 0u64;
        let mut microbiome_acquisition_eligible_candidates = 0u64;
        let mut microbiome_acquisition_base_candidates = 0u64;
        let mut microbiome_acquisition_correction_candidates = 0u64;
        let mut microbiome_acquisition_exact_probability_evaluations = 0u64;
        let mut microbiome_acquisition_event_count = 0u64;
        let mut microbiome_acquisition_treated_events = 0u64;
        let mut microbiome_treated_baseline_clearances = 0u64;
        let mut microbiome_same_day_clearances = 0u64;
        let mut microbiome_same_day_treated_clearances = 0u64;
        let mut infection_acquisition_candidates = 0u64;
        let mut infection_acquisition_eligible_candidates = 0u64;
        let mut infection_acquisition_event_count = 0u64;
        let mut infection_prevented_events = 0u64;
        let mut acquisition_expected_hazard = self
            .acquisition_expected_hazard_bacteria
            .map(ExpectedHazardReport::new);
        let mut local_persistence_incorporations_infection = 0u64;
        let mut local_persistence_incorporations_carriage = 0u64;
        let mut local_persistence_sample_hits_infection = 0u64;
        let mut local_persistence_sample_hits_carriage = 0u64;
        let mut acquisition_native_full_evaluation_applies = 0u64;
        let mut microbiome_clearance_events = 0u64;
        let mut microbiome_clearance_due_entries = 0u64;
        let mut microbiome_clearance_absent_entries = 0u64;
        let mut microbiome_clearance_superseded_entries = 0u64;
        let mut symptom_onset_evaluations = 0u64;
        let mut symptom_onsets = 0u64;
        let mut sepsis_onset_evaluations = 0u64;
        let mut sepsis_onsets = 0u64;
        let mut sepsis_recovery_evaluations = 0u64;
        let mut sepsis_recoveries = 0u64;
        let mut bacterial_test_evaluations = 0u64;
        let mut bacterial_identifications = 0u64;
        let mut resistance_test_evaluations = 0u64;
        let mut resistance_tests_initiated = 0u64;
        let mut resistance_result_evaluations = 0u64;
        let mut resistance_results = 0u64;
        let mut hospital_admission_groups = 0u64;
        let mut hospital_admission_candidates = 0u64;
        let mut hospital_admissions = 0u64;
        let mut hospital_discharges = 0u64;
        let mut calibration_collect_count = 0u64;
        let mut calibration_profile_cells = 0u64;
        let mut profiles_reclaimed = 0u64;
        let mut profile_feedback_evaluations = 0u64;
        let mut checksum = config.seed ^ (self.worker_id as u64).rotate_left(11);
        let mut pending_epoch_exchange = None;

        macro_rules! complete_pending_epoch_exchange {
            () => {
                if let Some(pending) = pending_epoch_exchange.take() {
                    let completion = self.complete_epoch_exchange(pending);
                    // Both exchange routes have committed the previous day
                    // before the next selection can read the new case mix.
                    if self.acquisition_events
                        && (pending.epoch + 1) % crate::engine_v3::treatment::empiric::PERIOD == 0
                    {
                        self.empiric.refresh(&self.profile_exchange.presentations);
                    }
                    if self.acquisition_events {
                        profile_feedback_evaluations = profile_feedback_evaluations
                            .checked_add(1)
                            .expect("v3 profile-feedback evaluation counter overflow");
                    }
                    profile_exchange_elapsed =
                        profile_exchange_elapsed.saturating_add(completion.profile_elapsed);
                    calibration_elapsed =
                        calibration_elapsed.saturating_add(completion.calibration_elapsed);
                    publish_barrier_elapsed =
                        publish_barrier_elapsed.saturating_add(completion.publish_barrier_elapsed);
                    commit_barrier_elapsed =
                        commit_barrier_elapsed.saturating_add(completion.commit_barrier_elapsed);
                    exchange_barrier_elapsed = exchange_barrier_elapsed
                        .saturating_add(completion.publish_barrier_elapsed)
                        .saturating_add(completion.commit_barrier_elapsed);
                    calibration_profile_cells =
                        calibration_profile_cells.wrapping_add(completion.reduced_cells);
                    calibration_collect_count =
                        calibration_collect_count.wrapping_add(completion.calibration_collects);
                    checksum ^= completion.checksum_delta;
                }
            };
        }

        for pass in 0..config.passes {
            let epoch = config
                .epoch_start
                .checked_add(
                    u64::try_from(pass)
                        .expect("v3 terminal-day invariant: pass index does not fit u64"),
                )
                .expect("v3 terminal-day invariant: epoch overflows u64 after preflight");
            let seed = config.seed ^ epoch.rotate_left(17);
            self.cdi
                .begin_day(epoch, self.treatments.current_people(), |p| {
                    self.treatments.current_mask(p)
                });
            let collect_calibration = config.calibration_collect_stride != 0
                && pass % config.calibration_collect_stride == 0;
            self.daily_summary.begin_day(collect_calibration);
            self.schema6_classification_tags.clear();
            self.schema6_targeted_starts.clear();
            if collect_calibration {
                #[cfg(test)]
                {
                    self.schema6_expected_start_epoch = Some(epoch);
                    self.schema6_expected_start_tags = Some(
                        (0..self.people)
                            .map(|person| {
                                (
                                    self.v1_output_region(person),
                                    self.care_population.is_hospitalized(person),
                                    self.alive_by_person[person] == 1,
                                )
                            })
                            .collect(),
                    );
                    self.schema6_microbiome_start_oracle = self.debug_schema6_microbiome();
                }
                // S24/S25 are current-v1 begin-of-day observations. Capture
                // them before any rule mutates carriage, infection, birth,
                // death, or care state.
                self.capture_pre_rule_at_risk_person_days(epoch);
            }
            // Record the opening values so tests can distinguish observations before and
            // after the rules. Testing and S69 publish after the rules run.
            #[cfg(any(test, debug_assertions))]
            {
                self.pre_rule_testing_identified_records_by_bacteria
                    .clone_from_slice(&self.identified_records_by_bacteria);
                self.pre_rule_testing_resistance_tested_records_by_bacteria
                    .clone_from_slice(&self.resistance_tested_records_by_bacteria);
                self.pre_rule_diagnostic_records = self.diagnostics.active_records();
            }
            #[cfg(feature = "v3-b17-mode-observer")]
            self.capture_b17_mode_pre_rule_stock(pass);
            if self.acquisition_events {
                let stage_start = Instant::now();
                self.capture_pre_rule_profile_observations();
                profile_exchange_elapsed =
                    profile_exchange_elapsed.saturating_add(stage_start.elapsed());
            }
            if collect_calibration {
                // Only the S61 carriage lane remains a start-of-step
                // resistance observation. Infection lanes are captured post-rule.
                let stage_start = Instant::now();
                self.capture_pre_rule_calibration_snapshot();
                calibration_elapsed = calibration_elapsed.saturating_add(stage_start.elapsed());
            }
            let stage_start = Instant::now();
            let vaccination = self.progress_birth_vaccinations(epoch, config.seed);
            birth_vaccinations = birth_vaccinations.wrapping_add(vaccination.events);
            birth_vaccination_witness_sum =
                birth_vaccination_witness_sum.wrapping_add(vaccination.witness_sum);
            birth_vaccination_witness_xor ^= vaccination.witness_xor;
            birth_elapsed = birth_elapsed.saturating_add(stage_start.elapsed());
            let stage_start = Instant::now();
            host_age_transitions =
                host_age_transitions.wrapping_add(self.progress_host_age_transitions(epoch));
            host_age_transition_elapsed =
                host_age_transition_elapsed.saturating_add(stage_start.elapsed());
            let stage_start = Instant::now();
            let immunodeficiency = self.progress_immunodeficiency(epoch, seed);
            immunodeficiency_transitions =
                immunodeficiency_transitions.wrapping_add(immunodeficiency.transitions);
            immunodeficiency_onsets = immunodeficiency_onsets.wrapping_add(immunodeficiency.onsets);
            immunodeficiency_recoveries =
                immunodeficiency_recoveries.wrapping_add(immunodeficiency.recoveries);
            immunodeficiency_elapsed =
                immunodeficiency_elapsed.saturating_add(stage_start.elapsed());
            if self.hospitalization {
                let stage_start = Instant::now();
                let (hospital, discharges, care_checksum) =
                    self.progress_hospitalization(epoch, seed);
                hospital_admission_groups =
                    hospital_admission_groups.wrapping_add(hospital.groups_visited);
                hospital_admission_candidates =
                    hospital_admission_candidates.wrapping_add(hospital.envelope_candidates);
                hospital_admissions = hospital_admissions.wrapping_add(hospital.admissions);
                hospital_discharges = hospital_discharges.wrapping_add(discharges);
                checksum ^= care_checksum.rotate_left((pass * 13 % 63) as u32);
                hospitalization_elapsed =
                    hospitalization_elapsed.saturating_add(stage_start.elapsed());
            }
            let stage_start = Instant::now();
            let travel = self.progress_travel(epoch, seed);
            travel_groups = travel_groups.wrapping_add(travel.groups_visited);
            travel_departure_candidates =
                travel_departure_candidates.wrapping_add(travel.departure_candidates);
            travel_departures = travel_departures.wrapping_add(travel.departures);
            travel_returns = travel_returns.wrapping_add(travel.returns);
            travel_elapsed = travel_elapsed.saturating_add(stage_start.elapsed());
            let stage_start = Instant::now();
            let (evaluations, onsets, clinical_checksum) = self.progress_sepsis_onset(epoch, seed);
            sepsis_onset_evaluations = sepsis_onset_evaluations.wrapping_add(evaluations);
            sepsis_onsets = sepsis_onsets.wrapping_add(onsets);
            checksum ^= clinical_checksum.rotate_left((pass * 7 % 63) as u32);
            clinical_elapsed = clinical_elapsed.saturating_add(stage_start.elapsed());
            let mut treatment_stage_start = Instant::now();
            self.synchronize_treatment_contexts();
            if let Some(mut observer) = self.journeys.take() {
                observer.before_prescribing(self);
                self.journeys = Some(observer);
            }
            self.expire_external_treatments(epoch);
            self.expire_planned_courses(epoch);
            self.review_cdi_prescriptions(epoch);
            let (cessation_evaluations, stops, treatment_checksum) =
                self.progress_treatment_cessation(epoch, seed);
            treatment_cessation_evaluations =
                treatment_cessation_evaluations.wrapping_add(cessation_evaluations);
            treatment_stops = treatment_stops.wrapping_add(stops);
            checksum ^= treatment_checksum.rotate_left((pass * 17 % 63) as u32);
            self.treatments.decay_and_refill(&self.treatment_program);
            self.synchronize_treatment_contexts();
            if self.epoch_exchange_lookahead {
                treatment_elapsed =
                    treatment_elapsed.saturating_add(treatment_stage_start.elapsed());
                complete_pending_epoch_exchange!();
                treatment_stage_start = Instant::now();
            }
            let (tracking, initiation, toxicity) =
                self.progress_treatment_observation_actions_and_toxicity(epoch, seed);
            let (
                tracking_updates,
                failure_assessments,
                failures,
                failure_switches,
                no_second_line,
                restarts,
                tracking_checksum,
            ) = tracking;
            treatment_tracking_updates = treatment_tracking_updates.wrapping_add(tracking_updates);
            treatment_failure_assessments =
                treatment_failure_assessments.wrapping_add(failure_assessments);
            treatment_failures = treatment_failures.wrapping_add(failures);
            treatment_failure_switches = treatment_failure_switches.wrapping_add(failure_switches);
            treatment_no_second_line = treatment_no_second_line.wrapping_add(no_second_line);
            treatment_restarts = treatment_restarts.wrapping_add(restarts);
            checksum ^= tracking_checksum.rotate_right((pass * 29 % 63) as u32);
            let (strata, eligible, candidates, starts, initiation_checksum) = initiation;
            treatment_initiation_strata = treatment_initiation_strata.wrapping_add(strata);
            treatment_initiation_eligible_people =
                treatment_initiation_eligible_people.wrapping_add(eligible);
            treatment_initiation_candidates =
                treatment_initiation_candidates.wrapping_add(candidates);
            treatment_starts = treatment_starts.wrapping_add(starts);
            checksum ^= initiation_checksum.rotate_right((pass * 19 % 63) as u32);
            let (toxicity_inputs, toxicity_evaluations, toxicity_stops, toxicity_checksum) =
                toxicity;
            treatment_toxicity_inputs = treatment_toxicity_inputs.wrapping_add(toxicity_inputs);
            treatment_toxicity_evaluations =
                treatment_toxicity_evaluations.wrapping_add(toxicity_evaluations);
            treatment_toxicity_stops = treatment_toxicity_stops.wrapping_add(toxicity_stops);
            self.daily_summary
                .add_scalar(DailyScalar::DrugStopsDueToToxicity, toxicity_stops);
            checksum ^= toxicity_checksum.rotate_left((pass * 23 % 63) as u32);
            treatment_elapsed = treatment_elapsed.saturating_add(treatment_stage_start.elapsed());

            let stage_start = Instant::now();
            let mortality = self.progress_mortality(epoch, seed);
            self.observe_course_days(epoch);
            if collect_calibration {
                self.case_fatality.finish_due(
                    epoch,
                    &self.death_day_by_person,
                    self.daily_summary.case_fatality_counts_mut(),
                    &mut self.pathway_summary.2,
                );
            }
            mortality_acute_people = mortality_acute_people.wrapping_add(mortality.acute_people);
            mortality_toxicity_groups =
                mortality_toxicity_groups.wrapping_add(mortality.toxicity_groups);
            mortality_toxicity_candidates =
                mortality_toxicity_candidates.wrapping_add(mortality.toxicity_candidates);
            mortality_background_groups =
                mortality_background_groups.wrapping_add(mortality.background_groups);
            mortality_background_envelope_candidates = mortality_background_envelope_candidates
                .wrapping_add(mortality.background_envelope_candidates);
            mortality_age_transitions =
                mortality_age_transitions.wrapping_add(mortality.age_transitions);
            deaths_total = deaths_total.wrapping_add(mortality.deaths_total);
            deaths_background = deaths_background.wrapping_add(mortality.deaths_background);
            deaths_sepsis = deaths_sepsis.wrapping_add(mortality.deaths_sepsis);
            deaths_infection_non_sepsis =
                deaths_infection_non_sepsis.wrapping_add(mortality.deaths_infection_non_sepsis);
            deaths_drug_toxicity =
                deaths_drug_toxicity.wrapping_add(mortality.deaths_drug_toxicity);
            self.daily_summary
                .add_scalar(DailyScalar::TotalDeaths, mortality.deaths_total);
            self.daily_summary
                .add_scalar(DailyScalar::DeathsBackground, mortality.deaths_background);
            self.daily_summary
                .add_scalar(DailyScalar::DeathsSepsis, mortality.deaths_sepsis);
            self.daily_summary.add_scalar(
                DailyScalar::DeathsInfectionNonSepsis,
                mortality.deaths_infection_non_sepsis,
            );
            self.daily_summary.add_scalar(
                DailyScalar::DeathsDrugToxicity,
                mortality.deaths_drug_toxicity,
            );
            checksum ^= mortality.checksum.rotate_left((pass * 31 % 63) as u32);
            mortality_elapsed = mortality_elapsed.saturating_add(stage_start.elapsed());

            if self.clinical_progression {
                let stage_start = Instant::now();
                let (evaluations, recoveries, clinical_checksum) =
                    self.progress_sepsis_recovery(epoch, seed);
                sepsis_recovery_evaluations = sepsis_recovery_evaluations.wrapping_add(evaluations);
                sepsis_recoveries = sepsis_recoveries.wrapping_add(recoveries);
                checksum ^= clinical_checksum.rotate_left((pass * 11 % 63) as u32);
                clinical_elapsed = clinical_elapsed.saturating_add(stage_start.elapsed());
            }

            let stage_start = Instant::now();
            self.treatments.rebuild_activity_snapshot();
            #[cfg(test)]
            {
                // Count the completed snapshot rebuild for this pass.
                self.snapshot_rebuild_sites.per_pass += 1;
            }
            treatment_elapsed = treatment_elapsed.saturating_add(stage_start.elapsed());
            if collect_calibration {
                let stage_start = Instant::now();
                self.daily_summary
                    .prepare_current_drug_people(self.treatments.current_people());
                calibration_elapsed = calibration_elapsed.saturating_add(stage_start.elapsed());
            }

            if self.acquisition_events {
                // A single-worker test moves the annual update ahead of acquisition and
                // skips it at commit. This reverses the expected order without allowing
                // concurrent readers. Production always writes at commit.
                #[cfg(test)]
                if epoch % 365 == 0 && self.ratchet_writer_moved_for_test() {
                    // SAFETY (test-only mutation leg): single-worker fixture;
                    // this thread is the sole writer with no concurrent
                    // reader (contract on `update_peak_marginal_prevalences`).
                    unsafe {
                        self.profile_exchange.update_peak_marginal_prevalences();
                    }
                }
                let stage_start = Instant::now();
                let acquisition = self.apply_acquisition_events_with_clearance_prefetch(
                    epoch,
                    seed,
                    config.clearance_prefetch_distance,
                );
                microbiome_acquisition_groups_visited = microbiome_acquisition_groups_visited
                    .wrapping_add(acquisition.microbiome.groups_visited);
                microbiome_acquisition_candidates = microbiome_acquisition_candidates
                    .wrapping_add(acquisition.microbiome.envelope_candidates);
                microbiome_acquisition_eligible_candidates =
                    microbiome_acquisition_eligible_candidates
                        .wrapping_add(acquisition.microbiome.eligible_candidates);
                microbiome_acquisition_base_candidates = microbiome_acquisition_base_candidates
                    .wrapping_add(acquisition.microbiome.base_candidates);
                microbiome_acquisition_correction_candidates =
                    microbiome_acquisition_correction_candidates
                        .wrapping_add(acquisition.microbiome.correction_candidates);
                microbiome_acquisition_exact_probability_evaluations =
                    microbiome_acquisition_exact_probability_evaluations
                        .wrapping_add(acquisition.microbiome.exact_probability_evaluations);
                microbiome_acquisition_event_count =
                    microbiome_acquisition_event_count.wrapping_add(acquisition.microbiome.events);
                microbiome_acquisition_treated_events = microbiome_acquisition_treated_events
                    .wrapping_add(acquisition.microbiome_treated_events);
                microbiome_treated_baseline_clearances = microbiome_treated_baseline_clearances
                    .wrapping_add(acquisition.treated_baseline_clearances);
                microbiome_same_day_clearances = microbiome_same_day_clearances
                    .wrapping_add(acquisition.same_day_microbiome_clearances);
                microbiome_same_day_treated_clearances = microbiome_same_day_treated_clearances
                    .wrapping_add(acquisition.same_day_treated_microbiome_clearances);
                infection_acquisition_candidates = infection_acquisition_candidates
                    .wrapping_add(acquisition.infection.envelope_candidates);
                infection_acquisition_eligible_candidates =
                    infection_acquisition_eligible_candidates
                        .wrapping_add(acquisition.infection.eligible_candidates);
                infection_acquisition_event_count =
                    infection_acquisition_event_count.wrapping_add(acquisition.infection.events);
                infection_prevented_events =
                    infection_prevented_events.wrapping_add(acquisition.infection_prevented);
                if let Some(pass_expected_hazard) = acquisition.infection.expected_hazard.as_ref() {
                    acquisition_expected_hazard
                        .as_mut()
                        .expect("enabled expected-hazard diagnostic must have a worker report")
                        .merge(pass_expected_hazard);
                }
                local_persistence_incorporations_infection =
                    local_persistence_incorporations_infection
                        .wrapping_add(acquisition.local_persistence_incorporations_infection);
                local_persistence_incorporations_carriage =
                    local_persistence_incorporations_carriage
                        .wrapping_add(acquisition.local_persistence_incorporations_carriage);
                local_persistence_sample_hits_infection = local_persistence_sample_hits_infection
                    .wrapping_add(acquisition.local_persistence_sample_hits_infection);
                local_persistence_sample_hits_carriage = local_persistence_sample_hits_carriage
                    .wrapping_add(acquisition.local_persistence_sample_hits_carriage);
                acquisition_native_full_evaluation_applies =
                    acquisition_native_full_evaluation_applies
                        .wrapping_add(acquisition.native_full_evaluations);
                microbiome_clearance_events = microbiome_clearance_events
                    .wrapping_add(acquisition.same_day_microbiome_clearances)
                    .wrapping_add(acquisition.microbiome_progress_clearances);
                microbiome_clearance_due_entries = microbiome_clearance_due_entries
                    .wrapping_add(acquisition.microbiome_clearance_due_entries);
                microbiome_clearance_absent_entries = microbiome_clearance_absent_entries
                    .wrapping_add(acquisition.microbiome_clearance_absent_entries);
                microbiome_clearance_superseded_entries = microbiome_clearance_superseded_entries
                    .wrapping_add(acquisition.microbiome_clearance_superseded_entries);
                mechanism_events = mechanism_events
                    .wrapping_add(acquisition.microbiome_progress_mechanism_evaluations);
                acquisition_infection_generation_elapsed = acquisition_infection_generation_elapsed
                    .saturating_add(acquisition.infection_generation_elapsed);
                acquisition_microbiome_generation_elapsed =
                    acquisition_microbiome_generation_elapsed
                        .saturating_add(acquisition.microbiome_generation_elapsed);
                acquisition_microbiome_evaluation_elapsed =
                    acquisition_microbiome_evaluation_elapsed
                        .saturating_add(acquisition.microbiome_evaluation_elapsed);
                acquisition_genotype_activation_elapsed = acquisition_genotype_activation_elapsed
                    .saturating_add(acquisition.genotype_activation_elapsed);
                acquisition_pair_commit_elapsed =
                    acquisition_pair_commit_elapsed.saturating_add(acquisition.pair_commit_elapsed);
                acquisition_infection_application_elapsed =
                    acquisition_infection_application_elapsed
                        .saturating_add(acquisition.infection_application_elapsed);
                checksum ^= acquisition.checksum.rotate_left((pass * 37 % 63) as u32)
                    ^ acquisition
                        .microbiome_progress_checksum
                        .rotate_left((pass * 5 % 63) as u32);
                let acquisition_total_elapsed = stage_start.elapsed();
                acquisition_elapsed = acquisition_elapsed.saturating_add(
                    acquisition_total_elapsed
                        .saturating_sub(acquisition.microbiome_progression_elapsed),
                );
                mechanism_elapsed =
                    mechanism_elapsed.saturating_add(acquisition.microbiome_progression_elapsed);
                progression_elapsed =
                    progression_elapsed.saturating_add(acquisition.microbiome_progression_elapsed);
                // Mark acquisition on the test clock to compare it with the annual
                // update.
                #[cfg(test)]
                self.profile_exchange.test_mark_acquisition_stage();
            }
            if collect_calibration {
                let stage_start = Instant::now();
                self.finish_daily_flow_frontiers();
                calibration_elapsed = calibration_elapsed.saturating_add(stage_start.elapsed());
            }

            if !self.acquisition_events {
                let stage_start = Instant::now();
                let (
                    pass_microbiome_clearances,
                    microbiome_mechanism_evaluations,
                    microbiome_checksum,
                    pass_clearance_due_entries,
                    pass_clearance_absent_entries,
                    pass_clearance_superseded_entries,
                ) = self.progress_microbiomes(epoch, seed, config.clearance_prefetch_distance);
                microbiome_clearance_events =
                    microbiome_clearance_events.wrapping_add(pass_microbiome_clearances);
                microbiome_clearance_due_entries =
                    microbiome_clearance_due_entries.wrapping_add(pass_clearance_due_entries);
                microbiome_clearance_absent_entries =
                    microbiome_clearance_absent_entries.wrapping_add(pass_clearance_absent_entries);
                microbiome_clearance_superseded_entries = microbiome_clearance_superseded_entries
                    .wrapping_add(pass_clearance_superseded_entries);
                mechanism_events = mechanism_events.wrapping_add(microbiome_mechanism_evaluations);
                checksum ^= microbiome_checksum.rotate_left((pass * 5 % 63) as u32);
                if self.deferred_carrier_reconciliation {
                    self.reconcile_infection_carriage();
                }
                let stage_elapsed = stage_start.elapsed();
                mechanism_elapsed = mechanism_elapsed.saturating_add(stage_elapsed);
                progression_elapsed = progression_elapsed.saturating_add(stage_elapsed);
            }

            let stage_start = Instant::now();
            let (
                pass_activity_pairs,
                infection_mechanism_evaluations,
                pass_activity_deferred_records,
                activity_checksum,
                pass_mdr_tb_multidrug_bonus_applications,
            ) = self.apply_activity(epoch, seed);
            if let Some(mut observer) = self.journeys.take() {
                observer.after_activity(epoch, self);
                self.journeys = Some(observer);
            }
            activity_pairs = activity_pairs.wrapping_add(pass_activity_pairs);
            activity_deferred_records =
                activity_deferred_records.wrapping_add(pass_activity_deferred_records);
            mdr_tb_multidrug_bonus_applications = mdr_tb_multidrug_bonus_applications
                .wrapping_add(pass_mdr_tb_multidrug_bonus_applications);
            mechanism_events = mechanism_events.wrapping_add(infection_mechanism_evaluations);
            checksum ^= activity_checksum.rotate_left((pass % 63) as u32);
            let stage_elapsed = stage_start.elapsed();
            mechanism_elapsed = mechanism_elapsed.saturating_add(stage_elapsed);
            activity_elapsed = activity_elapsed.saturating_add(stage_elapsed);

            let stage_start = Instant::now();
            let progression = self.progress_infections(epoch, seed);
            self.cdi.finish(
                |p| self.microbiomes.contains(p, cdi::CDI),
                |p| self.treatments.current_mask(p),
            );
            if epoch + 1 == sti::END {
                self.joints.end_window();
                if self.daily_summary.enabled() {
                    self.close_pathway_window();
                }
            }
            if let Some(mut observer) = self.journeys.take() {
                observer.follow_up(epoch as u32, self);
                self.journeys = Some(observer);
            }
            infection_updates = infection_updates.wrapping_add(progression.updates);
            mechanism_events = mechanism_events.wrapping_add(progression.mechanism_evaluations);
            clearance_candidates =
                clearance_candidates.wrapping_add(progression.clearance_candidates);
            immune_clearance_events =
                immune_clearance_events.wrapping_add(progression.immune_clearance_events);
            drug_assisted_infection_clearances = drug_assisted_infection_clearances
                .wrapping_add(progression.drug_assisted_clearances);
            drug_assisted_carriage_clearance_draws = drug_assisted_carriage_clearance_draws
                .wrapping_add(progression.drug_assisted_carriage_clearance_draws);
            drug_assisted_carriage_clearances = drug_assisted_carriage_clearances
                .wrapping_add(progression.drug_assisted_carriage_clearances);
            // EQ-01 P3 G1 clearances are recorded through the same daily
            // `record_microbiome_clearance` as ordinary carriage clearance, so
            // they also belong to the run's microbiome-clearance event count.
            microbiome_clearance_events = microbiome_clearance_events
                .wrapping_add(progression.drug_assisted_carriage_clearances);
            symptom_onset_evaluations =
                symptom_onset_evaluations.wrapping_add(progression.symptom_onset_evaluations);
            symptom_onsets = symptom_onsets.wrapping_add(progression.symptom_onsets);
            bacterial_test_evaluations =
                bacterial_test_evaluations.wrapping_add(progression.bacterial_test_evaluations);
            bacterial_identifications =
                bacterial_identifications.wrapping_add(progression.bacterial_identifications);
            resistance_test_evaluations =
                resistance_test_evaluations.wrapping_add(progression.resistance_test_evaluations);
            resistance_tests_initiated =
                resistance_tests_initiated.wrapping_add(progression.resistance_tests_initiated);
            resistance_result_evaluations = resistance_result_evaluations
                .wrapping_add(progression.resistance_result_evaluations);
            resistance_results = resistance_results.wrapping_add(progression.resistance_results);
            checksum ^= progression.checksum.rotate_left((pass * 3 % 63) as u32);
            progression_elapsed = progression_elapsed.saturating_add(stage_start.elapsed());

            // Physical clearance ends follow-up even on the onset day.
            let stage_start = Instant::now();
            self.reconcile_recovered_clinical_episodes();
            clinical_elapsed = clinical_elapsed.saturating_add(stage_start.elapsed());

            let stage_start = Instant::now();
            let (
                pass_hgt_mechanism_evaluations,
                pass_hgt_transfers,
                pass_hgt_donor_predicate_rejections,
                hgt_checksum,
            ) = self.progress_hgt_uniform(epoch, seed);
            if let Some(mut observer) = self.journeys.take() {
                observer.after_transfer(self);
                self.journeys = Some(observer);
            }
            mechanism_events = mechanism_events.wrapping_add(pass_hgt_mechanism_evaluations);
            hgt_mechanism_evaluations =
                hgt_mechanism_evaluations.wrapping_add(pass_hgt_mechanism_evaluations);
            hgt_transfers = hgt_transfers.wrapping_add(pass_hgt_transfers);
            hgt_donor_predicate_rejections =
                hgt_donor_predicate_rejections.wrapping_add(pass_hgt_donor_predicate_rejections);
            checksum ^= hgt_checksum.rotate_right((pass * 7 % 63) as u32)
                ^ pass_hgt_transfers.rotate_left((pass * 13 % 63) as u32);
            let stage_elapsed = stage_start.elapsed();
            hgt_elapsed = hgt_elapsed.saturating_add(stage_elapsed);
            mechanism_elapsed = mechanism_elapsed.saturating_add(stage_elapsed);

            if self.hospitalization {
                let stage_start = Instant::now();
                self.synchronize_care_contexts(epoch, seed);
                hospitalization_elapsed =
                    hospitalization_elapsed.saturating_add(stage_start.elapsed());
            }
            let stage_start = Instant::now();
            let (evaluations, drug_used) = {
                let treatments = &self.treatments;
                let alive = &self.alive_by_person;
                self.post_infection_evaluations.evaluate_due(
                    epoch,
                    |person, infection_start_day| {
                        (alive[person] != 0)
                            .then(|| treatments.drug_used_since(person, infection_start_day))
                    },
                )
            };
            post_infection_evaluations = post_infection_evaluations.wrapping_add(evaluations);
            post_infection_drug_used = post_infection_drug_used.wrapping_add(drug_used);
            treatment_elapsed = treatment_elapsed.saturating_add(stage_start.elapsed());

            let stage_start = Instant::now();
            let pass_births = self.progress_births(epoch, seed);
            births = births.wrapping_add(pass_births);
            self.daily_summary
                .add_scalar(DailyScalar::Births, pass_births);
            birth_elapsed = birth_elapsed.saturating_add(stage_start.elapsed());

            #[cfg(feature = "v3-b17-mode-observer")]
            self.b17_mode_observer.finish_day(pass);

            if self.acquisition_events || collect_calibration {
                // Pass both seeds together. Fresh priorities mix in the invocation, so
                // changing the worker count or splitting a run need not preserve them.
                // The retention key depends only on the absolute epoch.
                let profile_phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
                    fresh_seed: seed ^ (pass as u64).wrapping_mul(0xDB4F_0B91_75AE_2165),
                    retention_key: seed,
                };
                if self.acquisition_events {
                    let stage_start = Instant::now();
                    if (epoch + 1) % crate::engine_v3::treatment::empiric::PERIOD == 0 {
                        self.profile_exchange
                            .presentations
                            .submit(&mut self.empiric.counts);
                    }
                    // SAFETY: this shard is the unique logical owner of its
                    // worker slot for this exchange phase. The previous
                    // pending exchange has already completed — earlier in
                    // this pass under lookahead, or before the end of its
                    // own pass otherwise — so every prior-phase pair read
                    // finished before this prepare overwrites the scratch
                    // row.
                    unsafe {
                        self.prepare_profile_reservoir(profile_phase.fresh_seed);
                    }
                    profile_exchange_elapsed =
                        profile_exchange_elapsed.saturating_add(stage_start.elapsed());
                }
                if collect_calibration {
                    let stage_start = Instant::now();
                    self.capture_post_rule_regional_resistance_snapshot();
                    self.finish_daily_summary(epoch);
                    self.daily_summary_exchange.publish(
                        self.worker_id,
                        epoch,
                        &self.daily_summary,
                        [
                            &self.activity_sum_by_bacteria,
                            &self.max_activity_sum_by_bacteria,
                            &self.pure_activity_sum_by_bacteria,
                            &self.max_pure_activity_sum_by_bacteria,
                            &self.potential_activity_sum_by_bacteria,
                            &self.max_potential_activity_sum_by_bacteria,
                        ],
                    );
                    self.publish_schema6_classification_corrections(epoch);
                    self.summary_exchange.publish(
                        self.worker_id,
                        &self.infection_summary,
                        &self.microbiome_summary,
                    );
                    calibration_elapsed = calibration_elapsed.saturating_add(stage_start.elapsed());
                }
                let pipelined_generation = self.epoch_exchange_lookahead.then(|| {
                    self.pipelined_epoch_exchange.publish_arrive(|| {
                        if self.acquisition_events {
                            self.profile_exchange.reset_merge_cursor();
                        }
                    })
                });
                pending_epoch_exchange = Some(PendingEpochExchange {
                    epoch,
                    collect_calibration,
                    pipelined_generation,
                    profile_phase,
                });
                if !self.epoch_exchange_lookahead {
                    complete_pending_epoch_exchange!();
                }
            }

            let reclaim_profiles =
                self.profile_reclaim_stride != 0 && (pass + 1) % self.profile_reclaim_stride == 0;
            if reclaim_profiles && pending_epoch_exchange.is_some() {
                complete_pending_epoch_exchange!();
            }
            if reclaim_profiles {
                profiles_reclaimed = profiles_reclaimed.wrapping_add(
                    (self.infection_genotypes.reclaim_inactive_profiles()
                        + self
                            .microbiome_genotypes
                            .reclaim_inactive_profiles(&self.program)) as u64,
                );
            }
        }
        complete_pending_epoch_exchange!();
        let mut clinical_episode_output = self
            .clinical_episode_outputs
            .take()
            .map(ClinicalEpisodeOutputTracker::finish_horizon)
            .unwrap_or_default();
        clinical_episode_output.treatment_context_capacity_bytes =
            self.treatments.disable_context_tracking();
        clinical_episode_output.activity_snapshot_capacity_bytes = self
            .infections
            .iter_mut()
            .map(InfectionSlab::disable_output_activity_tracking)
            .sum();
        assert_eq!(
            profile_feedback_evaluations,
            if self.acquisition_events {
                config.passes as u64
            } else {
                0
            },
            "v3 profile-feedback completions must equal completed acquisition-enabled passes"
        );

        #[cfg(debug_assertions)]
        self.assert_clinical_aggregates();
        #[cfg(any(test, debug_assertions))]
        let (
            context_active_above_eps_records_by_bacteria,
            context_carrier_records_by_bacteria,
            context_currently_hospitalized_records_by_bacteria,
            context_resistant_records_by_bacteria,
            context_resistant_carrier_records_by_bacteria,
            context_resistant_currently_hospitalized_records_by_bacteria,
            context_hospital_acquired_sum_q_by_pair,
            context_hospitalized_positive_by_pair,
        ) = self.debug_infection_context_stocks();
        #[cfg(any(test, debug_assertions))]
        let context_hospitalized_sum_q_by_pair = self.debug_hospitalized_sum_q_by_pair();
        #[cfg(test)]
        let current_state_stocks = self.debug_current_state_stocks(if config.passes == 0 {
            0
        } else {
            let final_epoch = config
                .epoch_start
                .checked_add((config.passes - 1) as u64)
                .expect("v3 final current-state oracle epoch overflowed");
            self.age_delta_at(final_epoch)
        });
        #[cfg(any(test, debug_assertions))]
        let (
            genotype_detail_mic_sum_by_pair,
            genotype_detail_mic_lt2_by_pair,
            genotype_detail_mechanism_counts,
            genotype_detail_microbiome_resistant_by_bacteria,
            genotype_detail_microbiome_minority_by_bacteria,
            genotype_detail_microbiome_majority_by_bacteria,
        ) = self.debug_genotype_detail_stocks();

        // Keep monitoring independent of the CSV schema and the clinical draws.
        let mut course_by_syndrome = std::mem::replace(
            &mut self.course_by_syndrome,
            vec![CourseSummary::default(); V1_OUTPUT_SYNDROME_COUNT + 1],
        );
        for slab in &self.infections {
            if slab.course_centre.is_some() {
                for &s in &slab.syndrome {
                    course_by_syndrome[s as usize].unresolved += 1;
                }
            }
        }
        GenotypeEpochWorkerReport {
            journeys: self.journeys.take(),
            course_by_syndrome,
            sti_summary: std::mem::take(&mut self.sti_summary),
            bone_summary: std::mem::take(&mut self.joints.totals),
            cdi_summary: std::mem::take(&mut self.cdi.totals),
            bloodstream_summary: std::mem::take(&mut self.bloodstream_summary),
            pathway_summary: std::mem::take(&mut self.pathway_summary),
            #[cfg(test)]
            schema6_output_oracle: self.schema6_output_oracle.clone(),
            #[cfg(test)]
            schema6_model_state_sha256: self.schema6_model_state_digest(),
            #[cfg(test)]
            schema6_denominator_witness: std::mem::take(&mut self.schema6_denominator_witness),
            #[cfg(test)]
            sepsis_fading_crossings: std::mem::take(&mut self.sepsis_fading_crossings),
            #[cfg(test)]
            sepsis_testing_observations: std::mem::take(&mut self.sepsis_testing_observations),
            worker_id: self.worker_id,
            completed_passes: config.passes,
            affinity: CpuAffinity {
                observed_cpu: current_cpu(),
                ..self.affinity
            },
            people: self.people,
            carriage_records: self.microbiomes.len(),
            infection_records: self.infections.iter().map(InfectionSlab::len).sum(),
            treatment_records: self.treatments.active_record_count(),
            clinical_episode_output,
            treatment_cessation_evaluations,
            treatment_stops,
            treatment_initiation_strata,
            treatment_initiation_eligible_people,
            treatment_initiation_candidates,
            treatment_starts,
            treatment_toxicity_inputs,
            treatment_toxicity_evaluations,
            treatment_toxicity_stops,
            treatment_tracking_updates,
            treatment_failure_assessments,
            treatment_failures,
            treatment_failure_switches,
            treatment_no_second_line,
            treatment_restarts,
            post_infection_evaluations,
            post_infection_drug_used,
            mortality_acute_people,
            mortality_toxicity_groups,
            mortality_toxicity_candidates,
            mortality_background_groups,
            mortality_background_envelope_candidates,
            mortality_age_transitions,
            host_age_transitions,
            births,
            birth_vaccinations,
            birth_vaccination_witness_sum,
            birth_vaccination_witness_xor,
            vaccinated_people_by_bacteria: self
                .acquisition_population
                .vaccinated_counts()
                .collect(),
            deaths_total,
            deaths_background,
            deaths_sepsis,
            deaths_infection_non_sepsis,
            deaths_drug_toxicity,
            immunodeficiency_transitions,
            immunodeficiency_onsets,
            immunodeficiency_recoveries,
            travel_groups,
            travel_departure_candidates,
            travel_departures,
            travel_returns,
            mechanism_events,
            hgt_mechanism_evaluations,
            hgt_transfers,
            hgt_donor_predicate_rejections,
            activity_pairs,
            activity_deferred_records,
            infection_updates,
            clearance_candidates,
            immune_clearance_events,
            mdr_tb_multidrug_bonus_applications,
            drug_assisted_infection_clearances,
            drug_assisted_carriage_clearance_draws,
            drug_assisted_carriage_clearances,
            microbiome_acquisition_groups_visited,
            microbiome_acquisition_candidates,
            microbiome_acquisition_eligible_candidates,
            microbiome_acquisition_base_candidates,
            microbiome_acquisition_correction_candidates,
            microbiome_acquisition_exact_probability_evaluations,
            microbiome_acquisition_events: microbiome_acquisition_event_count,
            microbiome_acquisition_treated_events,
            microbiome_treated_baseline_clearances,
            microbiome_same_day_clearances,
            microbiome_same_day_treated_clearances,
            infection_acquisition_candidates,
            infection_acquisition_eligible_candidates,
            infection_acquisition_events: infection_acquisition_event_count,
            infection_prevented_events,
            acquisition_expected_hazard,
            local_persistence_incorporations_infection,
            local_persistence_incorporations_carriage,
            local_persistence_sample_hits_infection,
            local_persistence_sample_hits_carriage,
            acquisition_native_full_evaluation_applies,
            microbiome_clearance_events,
            microbiome_clearance_due_entries,
            microbiome_clearance_absent_entries,
            microbiome_clearance_superseded_entries,
            symptom_onset_evaluations,
            symptom_onsets,
            sepsis_onset_evaluations,
            sepsis_onsets,
            sepsis_recovery_evaluations,
            sepsis_recoveries,
            bacterial_test_evaluations,
            bacterial_identifications,
            resistance_test_evaluations,
            resistance_tests_initiated,
            resistance_result_evaluations,
            resistance_results,
            diagnostic_records: self.diagnostics.active_records(),
            #[cfg(any(test, debug_assertions))]
            testing_identified_records_by_bacteria: self.identified_records_by_bacteria.clone(),
            #[cfg(any(test, debug_assertions))]
            testing_resistance_records_by_bacteria: self
                .resistance_tested_records_by_bacteria
                .clone(),
            #[cfg(any(test, debug_assertions))]
            pre_rule_testing_identified_records_by_bacteria: self
                .pre_rule_testing_identified_records_by_bacteria
                .clone(),
            #[cfg(any(test, debug_assertions))]
            pre_rule_testing_resistance_tested_records_by_bacteria: self
                .pre_rule_testing_resistance_tested_records_by_bacteria
                .clone(),
            #[cfg(any(test, debug_assertions))]
            pre_rule_diagnostic_records: self.pre_rule_diagnostic_records,
            #[cfg(any(test, debug_assertions))]
            context_active_above_eps_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_carrier_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_currently_hospitalized_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_resistant_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_resistant_carrier_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_resistant_currently_hospitalized_records_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            context_hospital_acquired_sum_q_by_pair,
            #[cfg(any(test, debug_assertions))]
            context_hospitalized_positive_by_pair,
            #[cfg(any(test, debug_assertions))]
            context_hospitalized_sum_q_by_pair,
            #[cfg(test)]
            current_state_stocks,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_mic_sum_by_pair,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_mic_lt2_by_pair,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_mechanism_counts,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_microbiome_resistant_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_microbiome_minority_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            genotype_detail_microbiome_majority_by_bacteria,
            #[cfg(any(test, debug_assertions))]
            pre_rule_infection_summary: self.infection_summary.clone(),
            #[cfg(any(test, debug_assertions))]
            pre_rule_microbiome_summary: self.microbiome_summary.clone(),
            #[cfg(any(test, debug_assertions))]
            pre_rule_mechanism_counts: self.pre_rule_mechanism_counts.clone(),
            serious_resistance_records: self
                .infections
                .iter()
                .flat_map(|infection| infection.clinical_flags.iter())
                .filter(|&&flags| flags & INFECTION_SERIOUS_RESISTANCE != 0)
                .count(),
            serious_resistance_people: self
                .serious_resistance_infections_by_person
                .iter()
                .filter(|&&count| count != 0)
                .count(),
            symptomatic_infection_records: self.symptomatic_records_by_bacteria.iter().sum(),
            sepsis_infection_records: self.sepsis_records_by_bacteria.iter().sum(),
            symptomatic_people: self.symptomatic_people,
            sepsis_people: self.sepsis_people,
            alive_people: self.alive_people,
            unborn_people: self.unborn_people,
            hospital_admission_groups,
            hospital_admission_candidates,
            hospital_admissions,
            hospital_discharges,
            hospitalized_people: self.care_population.hospitalized_count(),
            profile_feedback_evaluations,
            profile_reservoir_profiles: self
                .worker_id
                .eq(&0)
                .then(|| self.profile_exchange.total_profiles())
                .unwrap_or(0),
            unique_profiles: self.infection_genotypes.unique_profile_count()
                + self.microbiome_genotypes.unique_profile_count(),
            active_profiles: self.infection_genotypes.active_profile_count()
                + self.microbiome_genotypes.active_profile_count(),
            profile_bytes: self.infection_genotypes.resident_profile_bytes()
                + self.microbiome_genotypes.resident_profile_bytes(),
            profiles_reclaimed,
            calibration_collect_count,
            calibration_profile_cells,
            mechanism_elapsed,
            hgt_elapsed,
            activity_elapsed,
            progression_elapsed,
            clinical_elapsed,
            treatment_elapsed,
            mortality_elapsed,
            host_age_transition_elapsed,
            birth_elapsed,
            immunodeficiency_elapsed,
            travel_elapsed,
            hospitalization_elapsed,
            acquisition_elapsed,
            acquisition_infection_generation_elapsed,
            acquisition_microbiome_generation_elapsed,
            acquisition_microbiome_evaluation_elapsed,
            acquisition_genotype_activation_elapsed,
            acquisition_pair_commit_elapsed,
            acquisition_infection_application_elapsed,
            profile_exchange_elapsed,
            publish_barrier_elapsed,
            commit_barrier_elapsed,
            exchange_barrier_elapsed,
            calibration_elapsed,
            elapsed: start.elapsed(),
            checksum,
        }
    }

    #[inline(never)]
    fn finish_daily_flow_frontiers(&mut self) {
        debug_assert!(self.daily_summary.enabled());
        self.daily_summary.finish_distinct_people();
        if self.microbiome_acquisition_summary_preaggregated {
            self.microbiome_acquisition_summary_preaggregated = false;
        } else {
            self.daily_summary.record_microbiome_acquisitions(
                self.microbiome_acquisition_events
                    .iter()
                    .map(|event| (event.person, event.bacteria)),
                self.program.bacteria_count(),
                self.treatments.activity_people_over_level(0.1),
            );
        }
    }

    /// S24/S25 begin-of-day person-day projection. The exact algebra uses
    /// maintained carriage occupancy and any-positive episode ownership:
    /// carrier-at-risk = carriers - owned carrier records;
    /// non-carrier-at-risk = living non-carriers - owned non-carrier
    /// infections. One record per person/bacterium is an engine invariant.
    fn capture_pre_rule_at_risk_person_days(&mut self, _epoch: u64) {
        debug_assert!(self.daily_summary.enabled());
        let living = self.alive_people as u64;
        #[cfg(test)]
        let mut witness = Schema6DenominatorWitness {
            time_step: _epoch,
            living_start: living,
            owned_by_bacteria: Vec::new(),
            carriers_start_by_bacteria: Vec::new(),
            owned_carriers_by_bacteria: Vec::new(),
        };
        for (bacteria, carriers) in self.acquisition_population.microbiome_counts().enumerate() {
            let mut owned = 0u64;
            let mut owned_carriers = 0u64;
            let slab = &self.infections[bacteria];
            for record in 0..slab.len() {
                let person = slab.person[record] as usize;
                if slab.level[record] > 0.0 && self.alive_by_person[person] == 1 {
                    owned += 1;
                    owned_carriers += u64::from(self.microbiomes.contains(person, bacteria));
                }
            }
            assert!(owned_carriers <= owned);
            assert!(owned_carriers <= carriers);
            assert!(carriers <= living);
            let owned_non_carriers = owned - owned_carriers;
            let living_non_carriers = living - carriers;
            assert!(owned_non_carriers <= living_non_carriers);
            assert_eq!(
                carriers - owned_carriers + living_non_carriers - owned_non_carriers + owned,
                living
            );
            #[cfg(test)]
            {
                witness.owned_by_bacteria.push(owned);
                witness.carriers_start_by_bacteria.push(carriers);
                witness.owned_carriers_by_bacteria.push(owned_carriers);
            }
            self.daily_summary.add_bacteria(
                DailyBacteriaCount::CarrierAtRiskPersonDays,
                bacteria,
                carriers - owned_carriers,
            );
            self.daily_summary.add_bacteria(
                DailyBacteriaCount::NonCarrierAtRiskPersonDays,
                bacteria,
                living_non_carriers - owned_non_carriers,
            );
        }
        #[cfg(test)]
        self.schema6_denominator_witness.push(witness);
    }

    /// B12 and S23 share one sparse post-rule traversal of people currently
    /// taking at least one drug. B12 applies the exact v1 person-level
    /// priority partition; S23 preserves one observation per due current
    /// course and positive-level infection.
    fn finish_current_treatment_outputs(&mut self, timestep: u64) {
        debug_assert!(self.daily_summary.enabled());
        // Current-v1 B18 is an end-of-day state projection: a same-day course
        // that has already stopped is absent, a surviving start
        // retains today's initiation date, and infection is intersected only
        // after D18 progression. This method runs at that post-rule boundary
        // and shares the existing sparse traversal of current-treatment people.
        let mut new_drug_initiations = 0u64;
        let mut course_starts = 0u64;
        let mut inpatients = 0u64;
        let mut inpatient_drug_days = 0u64;
        let mut inpatient_multiple = 0u64;
        let mut new_drug_initiations_with_active_infection = 0u64;
        let clinical_infections_by_person = &self.active_clinical_infections_by_person;
        let mut empiric = 0u64;
        let mut targeted = 0u64;
        let mut prophylaxis = 0u64;
        let mut other_active = 0u64;
        let mut other_no_active = 0u64;
        let mut other_unknown = 0u64;
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        let mut telemetry_stock = BTreeMap::<(u8, u8), u64>::new();
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        let mut telemetry_on_drug =
            vec![0u64; crate::simulation::population::DRUG_SHORT_NAMES.len()];
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        let mut telemetry_priority = [0u64; 7];
        let treatments = &self.treatments;
        let person_infections = &self.person_infections;
        let infections = &self.infections;
        let daily_summary = &mut self.daily_summary;
        for &person in treatments.current_people() {
            let person = person as usize;
            let ordinary = treatments.ordinary_mask(person);
            let mut saw_targeted = false;
            let mut saw_empiric = false;
            let mut saw_prophylaxis = false;
            let mut saw_other_active = false;
            let mut saw_other_no_active = false;
            let mut saw_unknown = false;
            let mut due_courses = 0u64;
            let mut starts_today = 0u64;
            let mut current_drugs = 0u64;
            // Every current course is active, even at zero level. The active
            // list also contains stopped courses with residual levels.
            for exposure in treatments.active_records_for_person(person) {
                if !exposure.is_current() {
                    continue;
                }
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    *telemetry_stock
                        .entry((exposure.drug, treatment_context_code(exposure.context)))
                        .or_default() += 1;
                    telemetry_on_drug[exposure.drug as usize] += 1;
                }
                // One physical course can serve several indications. Changes of
                // indication do not reset its current_start_day.
                current_drugs += 1;
                starts_today += u64::from(u64::from(exposure.current_start_day) == timestep);
                if ordinary & (1u64 << exposure.drug) == 0 {
                    continue;
                }
                due_courses +=
                    u64::from(u64::from(exposure.last_start_day).checked_add(5) == Some(timestep));
                match exposure.context {
                    TreatmentUseContext::Targeted => saw_targeted = true,
                    TreatmentUseContext::Empiric => saw_empiric = true,
                    TreatmentUseContext::Prophylaxis => saw_prophylaxis = true,
                    TreatmentUseContext::OtherActiveAsymptomaticModelledInfection => {
                        saw_other_active = true
                    }
                    TreatmentUseContext::OtherNoActiveModelledInfection => {
                        saw_other_no_active = true
                    }
                    #[cfg(feature = "prophylaxis-pool-telemetry")]
                    TreatmentUseContext::Other => saw_unknown = true,
                    TreatmentUseContext::None => saw_unknown = true,
                }
            }
            if ordinary == 0 {
                // External-only users have a separate subtype within Other.
            } else if saw_targeted {
                targeted += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority
                        [treatment_context_code(TreatmentUseContext::Targeted) as usize] += 1;
                }
            } else if saw_empiric {
                empiric += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority
                        [treatment_context_code(TreatmentUseContext::Empiric) as usize] += 1;
                }
            } else if saw_prophylaxis {
                prophylaxis += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority
                        [treatment_context_code(TreatmentUseContext::Prophylaxis) as usize] += 1;
                }
            } else if saw_other_active {
                other_active += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority[treatment_context_code(
                        TreatmentUseContext::OtherActiveAsymptomaticModelledInfection,
                    ) as usize] += 1;
                }
            } else if saw_other_no_active {
                other_no_active += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority[treatment_context_code(
                        TreatmentUseContext::OtherNoActiveModelledInfection,
                    ) as usize] += 1;
                }
            } else {
                debug_assert!(
                    saw_unknown,
                    "current treatment person has no current course"
                );
                other_unknown += 1;
                #[cfg(feature = "prophylaxis-pool-telemetry")]
                {
                    telemetry_priority
                        [treatment_context_code(TreatmentUseContext::Other) as usize] += 1;
                }
            }

            // Match number_in_hospital: day-end survivors classified at
            // day start. The sparse tags retain admissions and discharges.
            let in_hospital = self
                .schema6_classification_tags
                .get(&person)
                .map_or_else(|| self.care_population.is_hospitalized(person), |tag| tag.1);
            if in_hospital {
                inpatients += 1;
                inpatient_drug_days += current_drugs;
                inpatient_multiple += u64::from(current_drugs >= 2);
            }
            if starts_today > 0 {
                course_starts += starts_today;
                new_drug_initiations += 1;
                new_drug_initiations_with_active_infection +=
                    u64::from(clinical_infections_by_person[person] != 0);
            }

            if due_courses != 0 {
                for reference in person_infections.records_for_person(person) {
                    let bacteria = reference.bacteria as usize;
                    let record = reference.record as usize;
                    if infections[bacteria].level[record] > 0.0 {
                        daily_summary.add_bacteria(
                            DailyBacteriaCount::DrugFailures,
                            bacteria,
                            due_courses,
                        );
                    }
                }
            }
        }
        let external_only = daily_summary.external_counts_mut()[external::EXTERNAL_ONLY];
        daily_summary.set_scalar(DailyScalar::InpatientAntibioticUsers, inpatients);
        daily_summary.set_scalar(
            DailyScalar::InpatientAntibioticDrugDays,
            inpatient_drug_days,
        );
        daily_summary.set_scalar(
            DailyScalar::InpatientMultipleAntibioticUsers,
            inpatient_multiple,
        );
        daily_summary.set_scalar(DailyScalar::AntibioticCourseStarts, course_starts);
        daily_summary.set_scalar(DailyScalar::NewDrugInitiationsCount, new_drug_initiations);
        daily_summary.set_scalar(
            DailyScalar::NewDrugInitiationsCountInfected,
            new_drug_initiations_with_active_infection,
        );
        daily_summary.set_scalar(DailyScalar::CurrentlyTakingDrugCountEmpiric, empiric);
        daily_summary.set_scalar(DailyScalar::CurrentlyTakingDrugCountTargeted, targeted);
        daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCountProphylaxis,
            prophylaxis,
        );
        daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCountOther,
            other_active + other_no_active + other_unknown + external_only,
        );
        daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCountOtherNoActiveModelledInfection,
            other_no_active,
        );
        daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection,
            other_active,
        );
        daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCountOtherUnknownOrLegacy,
            other_unknown,
        );
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        {
            assert_eq!(
                telemetry_priority[treatment_context_code(TreatmentUseContext::Empiric) as usize],
                empiric,
                "prophylaxis telemetry empiric person projection drifted from the context scalar"
            );
            assert_eq!(
                telemetry_priority[treatment_context_code(TreatmentUseContext::Targeted) as usize],
                targeted,
                "prophylaxis telemetry targeted person projection drifted from the context scalar"
            );
            assert_eq!(
                telemetry_priority
                    [treatment_context_code(TreatmentUseContext::Prophylaxis) as usize],
                prophylaxis,
                "prophylaxis telemetry prophylaxis person projection drifted from the context scalar"
            );
            assert_eq!(
                telemetry_priority
                    [treatment_context_code(TreatmentUseContext::OtherActiveAsymptomaticModelledInfection)
                        as usize],
                other_active,
                "prophylaxis telemetry active-other person projection drifted from the context scalar"
            );
            assert_eq!(
                telemetry_priority
                    [treatment_context_code(TreatmentUseContext::OtherNoActiveModelledInfection)
                        as usize],
                other_no_active,
                "prophylaxis telemetry no-active-other person projection drifted from the context scalar"
            );
            assert_eq!(
                telemetry_priority[treatment_context_code(TreatmentUseContext::Other) as usize],
                other_unknown,
                "prophylaxis telemetry unknown-other person projection drifted from the context scalar"
            );
        }
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        record_prophylaxis_stock(
            timestep,
            &telemetry_stock,
            &telemetry_on_drug,
            &telemetry_priority,
        );
    }

    #[inline(never)]
    fn finish_daily_summary(&mut self, timestep: u64) {
        debug_assert!(self.daily_summary.enabled());
        #[cfg(debug_assertions)]
        self.assert_daily_stock_counters();

        self.daily_summary.finish_long_infection_people();
        self.observe_sti_prevalence(timestep);
        self.record_external_stocks();
        self.finish_current_treatment_outputs(timestep);
        self.infection_genotypes.collect_potential_activity_into(
            &self.program,
            timestep,
            self.treatment_program.minimal_potency_threshold(),
            &mut self.potential_activity_sum_by_bacteria,
            &mut self.max_potential_activity_sum_by_bacteria,
        );

        self.daily_summary
            .set_scalar(DailyScalar::TotalPopulation, self.alive_people as u64);
        self.daily_summary
            .set_scalar(DailyScalar::UnbornPopulation, self.unborn_people as u64);
        self.daily_summary.set_scalar(
            DailyScalar::TotalCurrentlyInfected,
            self.clinically_infected_people as u64,
        );
        self.daily_summary.set_scalar(
            DailyScalar::CurrentlyTakingDrugCount,
            self.treatments.current_people_count() as u64,
        );
        self.daily_summary.set_scalar(
            DailyScalar::TakingTwoDrugsCount,
            self.treatments.current_people_with_multiple_drugs() as u64,
        );
        self.daily_summary.set_scalar(
            DailyScalar::NumberInHospital,
            self.schema6_hospital_population(),
        );
        self.daily_summary.set_scalar(
            DailyScalar::NumberSeverelyImmunosuppressed,
            self.immunodeficient_people as u64,
        );
        self.daily_summary
            .set_scalar(DailyScalar::NumberWithSepsis, self.sepsis_people as u64);
        self.daily_summary.set_scalar(
            DailyScalar::NumberWithAnyBacteriaMicrobiome,
            self.microbiomes.occupied_people() as u64,
        );
        // S01 counts `<bacteria>_currently_infected` only for `level > INFECTION_EPS`
        // (`13e99a3`). After worker reduction, `DailySummaryExchange::commit` writes the
        // maintained above-epsilon stock into the Infections range. Raw slab occupancy
        // serves only as a diagnostic.
        self.daily_summary.set_bacteria_counts(
            DailyBacteriaCount::MicrobiomePresence,
            self.acquisition_population
                .microbiome_counts()
                .enumerate()
                .map(|(bacteria, count)| {
                    u64::from(self.program.has_microbiome_compartment(bacteria)) * count
                }),
        );
        self.daily_summary.set_bacteria_counts(
            DailyBacteriaCount::MicrobiomeResistantPresence,
            self.microbiome_genotypes
                .stored_resistant_record_counts(&self.program)
                .enumerate()
                .map(|(bacteria, count)| {
                    u64::from(self.program.has_microbiome_compartment(bacteria)) * count
                }),
        );
        self.daily_summary.set_bacteria_counts(
            DailyBacteriaCount::SymptomaticInfections,
            self.symptomatic_records_by_bacteria
                .iter()
                .map(|&count| count as u64),
        );
        self.daily_summary.set_bacteria_counts(
            DailyBacteriaCount::SepsisInfections,
            self.sepsis_records_by_bacteria
                .iter()
                .map(|&count| count as u64),
        );
    }

    fn schema6_hospital_population(&self) -> u64 {
        let mut count = self.care_population.hospitalized_count() as i64;
        for (&person, &(_, hospitalized)) in &self.schema6_classification_tags {
            if self.alive_by_person[person] == 1 {
                count += i64::from(hospitalized)
                    - i64::from(self.care_population.is_hospitalized(person));
            }
        }
        count
            .try_into()
            .expect("published hospital population underflow")
    }

    /// Test-only logical state witness. Deliberately excludes output logs,
    /// output activity masks, timers, derived indexes and allocation capacity.
    #[cfg(test)]
    fn schema6_model_state_digest(&self) -> String {
        use sha2::{Digest, Sha256};
        let mut digest = Sha256::new();
        // This sparse work drives tomorrow's state, unlike output-only logs.
        // Include its actual order without an O(people * pending) lookup.
        for (&person, &day) in &self.recent_sepsis_recoveries {
            digest.update(b"recent_sepsis_recovery");
            digest.update((person as u64).to_le_bytes());
            digest.update(day.to_le_bytes());
        }
        digest.update(b"pending_lingering_sepsis_clears");
        digest.update((self.pending_lingering_sepsis_clears.len() as u64).to_le_bytes());
        for &(person, bacteria) in &self.pending_lingering_sepsis_clears {
            digest.update((self.global_start as u64 + person as u64).to_le_bytes());
            digest.update((bacteria as u64).to_le_bytes());
        }
        // Queue order determines which people the geometric draws reach.
        for (person, end) in self.serious_illness.scheduled_episodes() {
            digest.update(b"serious_illness");
            digest.update((self.global_start as u64 + u64::from(person)).to_le_bytes());
            digest.update(end.to_le_bytes());
            digest.update([u8::from(self.serious_illness.contains(person))]);
        }
        for person in 0..self.people {
            digest.update(
                format!(
                    "{:?}",
                    (
                        self.global_start + person,
                        self.age_days_at_anchor_by_person[person],
                        self.alive_by_person[person],
                        self.death_day_by_person[person],
                        self.death_cause_by_person[person],
                        self.immunodeficient_by_person[person],
                        self.travel_population.current_region(person),
                        self.care_population.is_hospitalized(person),
                        self.acquisition_population.disruption(person)
                    )
                )
                .as_bytes(),
            );
            for exposure in self.treatments.records_for_person(person) {
                digest.update(
                    format!(
                        "{:?}",
                        (
                            exposure.drug,
                            exposure.level.to_bits(),
                            exposure.current_start_day,
                            exposure.last_start_day
                        )
                    )
                    .as_bytes(),
                );
            }
            for bacteria in 0..self.infections.len() {
                let present = self.microbiomes.contains(person, bacteria);
                digest.update([u8::from(present)]);
                if present {
                    digest.update(self.microbiomes.mask(person, bacteria).to_le_bytes());
                }
            }
        }
        for slab in &self.infections {
            digest.update(
                format!(
                    "{:?}",
                    (
                        &slab.person,
                        &slab.stream,
                        &slab.any_mask,
                        &slab.majority_mask,
                        &slab.profile,
                        &slab.syndrome,
                        &slab.level,
                        &slab.baseline_change,
                        &slab.response_multiplier
                    )
                )
                .as_bytes(),
            );
            digest.update(
                format!(
                    "{:?}",
                    (
                        &slab.level_at_treatment_start,
                        &slab.days_on_treatment,
                        &slab.treatment_failure_assessed,
                        &slab.drug_stopped_with_infection_day,
                        &slab.level_at_drug_cessation,
                        &slab.stopped_drug,
                        &slab.restart_window_assessed,
                        &slab.antibiotic_effect
                    )
                )
                .as_bytes(),
            );
            digest.update(
                format!(
                    "{:?}",
                    (
                        &slab.resistance_activity_eligible_day,
                        &slab.clearance_base_log_odds,
                        &slab.clearance_duration_days,
                        &slab.course,
                        &slab.clinical_flags,
                        &slab.sepsis_duration_days,
                        &slab.diagnostic_slot
                    )
                )
                .as_bytes(),
            );
        }
        format!("{:x}", digest.finalize())
    }

    fn publish_schema6_classification_corrections(&self, epoch: u64) {
        let mut row = self
            .daily_summary_exchange
            .current_state_live_row(self.worker_id);
        if !row.is_empty() {
            let layout = crate::engine_v3::daily_summary::DailyCurrentStateSummaryLayout::new(
                self.infections.len(),
                self.program.drug_count(),
            );
            let mut adjust = |field, offset: usize, change: i64| {
                let index = layout.field_range(field).start + offset;
                row[index] = row[index]
                    .checked_add_signed(change)
                    .expect("classification correction outside count bounds");
            };
            for (&person, &(region, hospitalized)) in &self.schema6_classification_tags {
                if self.alive_by_person[person] != 1 {
                    continue;
                }
                let current_region = self.v1_output_region(person);
                let current_hospitalized = self.care_population.is_hospitalized(person);
                if region != current_region {
                    let age = age_at_delta(
                        self.age_days_at_anchor_by_person[person],
                        self.age_delta_at(epoch),
                    );
                    let age_group = current_state::v1_output_age_group(age);
                    adjust(
                        DailyCurrentStateField::LivingByRegionAge,
                        usize::from(current_region) * 5 + age_group,
                        -1,
                    );
                    adjust(
                        DailyCurrentStateField::LivingByRegionAge,
                        usize::from(region) * 5 + age_group,
                        1,
                    );
                    let mut mask = self.treatments.current_mask(person);
                    while mask != 0 {
                        let drug = mask.trailing_zeros() as usize;
                        mask &= mask - 1;
                        adjust(
                            DailyCurrentStateField::OnDrugByRegionDrug,
                            usize::from(current_region) * self.program.drug_count() + drug,
                            -1,
                        );
                        adjust(
                            DailyCurrentStateField::OnDrugByRegionDrug,
                            usize::from(region) * self.program.drug_count() + drug,
                            1,
                        );
                    }
                }
                if current_hospitalized {
                    adjust(
                        DailyCurrentStateField::HospitalizedByRegion,
                        usize::from(current_region),
                        -1,
                    );
                }
                if hospitalized {
                    adjust(
                        DailyCurrentStateField::HospitalizedByRegion,
                        usize::from(region),
                        1,
                    );
                }
            }
        }
        self.daily_summary_exchange
            .publish_schema6_observation_overrides(
                self.worker_id,
                &row,
                &self.schema6_context_snapshot,
            );
    }

    #[cfg(debug_assertions)]
    fn assert_daily_stock_counters(&self) {
        let alive_people = self
            .alive_by_person
            .iter()
            .map(|&alive| alive as usize)
            .sum::<usize>();
        let unborn_people = self
            .alive_by_person
            .iter()
            .zip(&self.death_day_by_person)
            .filter(|&(alive, death_day)| *alive == 0 && *death_day == u32::MAX)
            .count();
        let clinically_infected_people = self
            .active_clinical_infections_by_person
            .iter()
            .filter(|&&count| count != 0)
            .count();
        let immunodeficient_people = self
            .immunodeficient_by_person
            .iter()
            .zip(&self.alive_by_person)
            .filter(|&(state, alive)| *state != IMMUNODEFICIENCY_NONE && *alive != 0)
            .count();
        assert_eq!(self.alive_people, alive_people);
        assert_eq!(self.unborn_people, unborn_people);
        assert_eq!(self.clinically_infected_people, clinically_infected_people);
        assert_eq!(self.immunodeficient_people, immunodeficient_people);
        // At daily publication the tracker's reportable count must agree with the
        // clinical count. In particular, `kill_person` must finish its per-record updates
        // and clear the person's count before this check.
        assert_eq!(
            self.current_state.reportable_counts(),
            self.active_clinical_infections_by_person.as_slice(),
            "v3 current-state reportable counts diverged from clinical counts"
        );
        assert_eq!(
            self.acquisition_population.microbiome_counts().sum::<u64>(),
            self.microbiomes.len() as u64
        );
    }

    fn complete_epoch_exchange(&self, pending: PendingEpochExchange) -> EpochExchangeCompletion {
        if let Some(target_generation) = pending.pipelined_generation {
            return self.complete_pipelined_epoch_exchange(pending, target_generation);
        }
        let mut completion = EpochExchangeCompletion::default();
        let barrier_start = Instant::now();
        self.epoch_exchange_barrier
            .wait_with_last(self.worker_id, || {
                if self.acquisition_events {
                    self.profile_exchange.reset_merge_cursor();
                }
            });
        completion.publish_barrier_elapsed = barrier_start.elapsed();

        if self.acquisition_events {
            let stage_start = Instant::now();
            // SAFETY: this shard is the unique logical owner of its worker
            // slot and workspace for this merge phase. The publication
            // barrier above released every scratch writer (and its last
            // arrival reset the dynamic cursor) before this merge; the
            // commit barrier below holds every reader until all merge
            // owners return, so old-state readers and next-phase scratch
            // writers are excluded.
            unsafe {
                self.profile_exchange.merge_worker(
                    self.worker_id,
                    self.acquisition_program.community_profile_cache_retention(),
                    self.acquisition_program.hospital_profile_cache_retention(),
                    pending.profile_phase.retention_key,
                    crate::engine_v3::profile_reservoir::profile_dynamic_merge_enabled(),
                );
            }
            completion.profile_elapsed = stage_start.elapsed();
        }
        if pending.collect_calibration {
            let stage_start = Instant::now();
            completion.reduced_cells = self.summary_exchange.reduce(self.worker_id);
            self.daily_summary_exchange.reduce(self.worker_id);
            completion.calibration_elapsed = stage_start.elapsed();
        }

        let mut global_checksum = 0u64;
        let barrier_start = Instant::now();
        let was_last = self
            .epoch_exchange_barrier
            .wait_with_last(self.worker_id, || {
                if self.acquisition_events {
                    // SAFETY: this closure runs only on the global-last worker
                    // while every other worker waits at the barrier; readers
                    // are released only after the closure returns (sole
                    // writer, barred readers; contracts on
                    // `update_empiric_max_resistance_prevalences` and
                    // `update_peak_marginal_prevalences`).
                    unsafe {
                        self.profile_exchange
                            .update_empiric_max_resistance_prevalences();
                        // Skip the annual update only when a test already ran it before
                        // acquisition.
                        if pending.epoch % 365 == 0 && !self.ratchet_writer_moved_for_test() {
                            self.profile_exchange.update_peak_marginal_prevalences();
                        }
                    }
                }
                if pending.collect_calibration {
                    global_checksum = self.summary_exchange.global_checksum();
                    self.summary_exchange.commit(pending.epoch);
                    self.daily_summary_exchange.commit(pending.epoch);
                    self.regional_resistance_exchange.commit(pending.epoch);
                }
            });
        completion.commit_barrier_elapsed = barrier_start.elapsed();
        if pending.collect_calibration {
            completion.calibration_collects = 1;
            if was_last {
                completion.checksum_delta = global_checksum;
            }
        }
        completion
    }

    fn complete_pipelined_epoch_exchange(
        &self,
        pending: PendingEpochExchange,
        target_generation: usize,
    ) -> EpochExchangeCompletion {
        let coordinator = &self.pipelined_epoch_exchange;
        let mut completion = EpochExchangeCompletion::default();
        let publish_wait_start = Instant::now();
        coordinator.wait_until_ready(target_generation);
        completion.publish_barrier_elapsed = publish_wait_start.elapsed();
        completion.calibration_collects = u64::from(pending.collect_calibration);
        if pending.collect_calibration && self.pipelined_partitioned_summary {
            // Keep cell accounting per logical owner even when a different
            // worker has already finished this partition during lookahead.
            completion.reduced_cells = (self.summary_exchange.cell_range(self.worker_id).len()
                * coordinator.parties) as u64;
        }

        if coordinator.committed_generation.0.load(Ordering::Acquire) >= target_generation {
            return completion;
        }

        if pending.collect_calibration {
            let stage_start = Instant::now();
            if self.pipelined_partitioned_summary {
                coordinator.reduce_summaries(
                    pending.epoch,
                    &self.daily_summary_exchange,
                    &self.summary_exchange,
                    &self.regional_resistance_exchange,
                );
            } else if coordinator.genotype.claim(1).is_some() {
                // The serial reference route claims a single task for all logs.
                completion.reduced_cells = self.summary_exchange.reduce_all();
                self.daily_summary_exchange.reduce_all();
                self.summary_exchange.commit(pending.epoch);
                self.daily_summary_exchange.commit(pending.epoch);
                self.regional_resistance_exchange.commit(pending.epoch);
                coordinator
                    .summaries_committed
                    .0
                    .store(PipelinedEpochExchange::SUMMARY_COUNT, Ordering::Release);
            }
            completion.calibration_elapsed = stage_start.elapsed();
        }

        if self.acquisition_events {
            let stage_start = Instant::now();
            // SAFETY: this shard is the unique logical owner of its worker
            // slot and workspace for this merge phase. wait_until_ready
            // observed this exchange's ready generation: every scratch
            // writer published, and the last publisher reset the dynamic
            // cursor and zeroed the pair-completion counter, before any
            // merge for this generation. Each owner publishes its pairs by
            // one AcqRel increment. The full-count Acquire wait and the
            // committed-generation gate below exclude old-state readers
            // and the next phase before any reuse.
            unsafe {
                self.profile_exchange.merge_worker_counted(
                    self.worker_id,
                    self.acquisition_program.community_profile_cache_retention(),
                    self.acquisition_program.hospital_profile_cache_retention(),
                    pending.profile_phase.retention_key,
                    crate::engine_v3::profile_reservoir::profile_dynamic_merge_enabled(),
                    &coordinator.profile_pairs_completed.0,
                );
            }
            completion.profile_elapsed = stage_start.elapsed();
        }

        let commit_wait_start = Instant::now();
        if self.acquisition_events {
            spin_until_generation_reaches(
                &coordinator.profile_pairs_completed.0,
                self.profile_exchange.merge_pair_count(),
                &coordinator.fault,
                "pipelined exchange (profile pairs)",
            );
        }
        if pending.collect_calibration {
            coordinator.wait_for_summaries();
        }

        if coordinator
            .commit_claimed
            .0
            .compare_exchange(0, 1, Ordering::AcqRel, Ordering::Acquire)
            .is_ok()
        {
            if self.acquisition_events {
                // SAFETY: single winner of the `commit_claimed` CAS; all
                // profile merge pairs completed above and
                // `committed_generation` is only published after these writes,
                // while the other workers wait in `wait_until_committed`
                // (sole writer, barred readers; contracts on
                // `update_empiric_max_resistance_prevalences` and
                // `update_peak_marginal_prevalences`).
                unsafe {
                    self.profile_exchange
                        .update_empiric_max_resistance_prevalences();
                    // Skip the annual update only when a test already ran it before
                    // acquisition.
                    if pending.epoch % 365 == 0 && !self.ratchet_writer_moved_for_test() {
                        self.profile_exchange.update_peak_marginal_prevalences();
                    }
                }
            }
            if pending.collect_calibration {
                completion.checksum_delta = self.summary_exchange.global_checksum();
            }
            coordinator
                .committed_generation
                .0
                .store(target_generation, Ordering::Release);
        } else {
            coordinator.wait_until_committed(target_generation);
        }
        completion.commit_barrier_elapsed = commit_wait_start.elapsed();
        completion
    }

    /// Whether a test moved the annual update ahead of acquisition on this shard. Always
    /// `false` outside tests.
    #[inline(always)]
    fn ratchet_writer_moved_for_test(&self) -> bool {
        #[cfg(test)]
        {
            self.ratchet_writer_moved_for_test
        }
        #[cfg(not(test))]
        {
            false
        }
    }

    #[inline]
    fn schedule_microbiome_clearance(
        &mut self,
        person: usize,
        bacteria: usize,
        due: u32,
        current_day: u64,
    ) {
        let pair = microbiome_pair(person, bacteria, self.program.bacteria_count());
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            self.microbiomes.set_clearance_due(person, bacteria, due);
            self.microbiome_clearance_wheel
                .schedule(pair, due, current_day);
        }
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            let version = self
                .microbiomes
                .replace_clearance_schedule(person, bacteria);
            if version.wrapped {
                self.microbiome_clearance_wheel.remove_pair(pair);
            }
            self.microbiome_clearance_wheel.schedule_versioned(
                pair,
                due,
                current_day,
                version.value,
            );
        }
    }

    #[inline]
    fn schedule_microbiome_resistance(
        &mut self,
        person: usize,
        bacteria: usize,
        due: u32,
        current_day: u64,
    ) {
        let pair = microbiome_pair(person, bacteria, self.program.bacteria_count());
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            self.microbiomes.set_reversion_due(person, bacteria, due);
            self.microbiome_resistance_wheel
                .schedule(pair, due, current_day);
        }
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            let version = self
                .microbiomes
                .replace_resistance_schedule(person, bacteria);
            if version.wrapped {
                self.microbiome_resistance_wheel.remove_pair(pair);
            }
            self.microbiome_resistance_wheel.schedule_versioned(
                pair,
                due,
                current_day,
                version.value,
            );
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    fn reschedule_versioned_microbiome_pair(
        &mut self,
        person: usize,
        bacteria: usize,
        timestep: u64,
        seed: u64,
    ) {
        if !self.microbiomes.contains(person, bacteria) {
            return;
        }
        if self.infection_episode_blocks_carriage(person, bacteria) {
            return;
        }
        // Repair invalid stored bits before rescheduling. Valid records pass through
        // unchanged.
        repair_microbiome_stored_record(
            &self.program,
            &mut self.microbiomes,
            &mut self.microbiome_genotypes,
            &mut self.hgt_donor_index,
            &self.acquisition_population,
            person,
            bacteria,
            MicrobiomeRepairSchedule::CallerInstallsImmediate,
            &mut self.microbiome_resistance_wheel,
            &mut self.microbiome_resistance_dirty_pairs,
        );
        let active_drugs = self.treatments.active_mask(person);
        let hospitalized = self.care_population.is_hospitalized(person);
        let mask = self.microbiomes.mask(person, bacteria);
        let due = self
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                bacteria,
                mask,
                active_drugs,
                hospitalized,
                timestep,
                microbiome_resistance_event_seed(
                    seed,
                    timestep,
                    self.global_start + person,
                    bacteria,
                ) ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM,
            );
        self.schedule_microbiome_resistance(person, bacteria, due, timestep);
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    fn reschedule_versioned_microbiome_person(&mut self, person: usize, timestep: u64, seed: u64) {
        let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
        while bacteria_mask != 0 {
            let bacteria = bacteria_mask.trailing_zeros() as usize;
            bacteria_mask &= bacteria_mask - 1;
            self.reschedule_versioned_microbiome_pair(person, bacteria, timestep, seed);
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    fn reschedule_versioned_context_changes(
        &mut self,
        dynamic_people: &[u32],
        previous_dynamic: &[u32],
        timestep: u64,
        seed: u64,
    ) {
        for &person in dynamic_people {
            let person = person as usize;
            let context = microbiome_resistance_context(
                self.treatments.active_generation(person),
                self.care_population.is_hospitalized(person),
            );
            if self.microbiome_resistance_context_by_person[person] == context {
                continue;
            }
            self.microbiome_resistance_context_by_person[person] = context;
            self.reschedule_versioned_microbiome_person(person, timestep, seed);
        }
        for &person in previous_dynamic {
            let person = person as usize;
            if self.microbiome_person_is_dynamic(person) {
                continue;
            }
            let context =
                microbiome_resistance_context(self.treatments.active_generation(person), false);
            if self.microbiome_resistance_context_by_person[person] == context {
                continue;
            }
            self.microbiome_resistance_context_by_person[person] = context;
            self.reschedule_versioned_microbiome_person(person, timestep, seed);
        }
    }

    #[cfg(feature = "v3-versioned-pair-events")]
    fn reschedule_versioned_dirty_pairs(&mut self, timestep: u64, seed: u64) {
        let mut dirty = std::mem::take(&mut self.microbiome_resistance_dirty_pairs);
        dirty.sort_unstable();
        dirty.dedup();
        let bacteria_count = self.program.bacteria_count();
        for pair in dirty.iter().copied() {
            let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
            self.reschedule_versioned_microbiome_pair(person, bacteria, timestep, seed);
        }
        dirty.clear();
        self.microbiome_resistance_dirty_pairs = dirty;
    }

    fn initialize_microbiome_clearance_calendar(&mut self, first_day: u64, seed: u64) {
        if self.microbiome_clearance_initialized {
            return;
        }
        let bacteria_count = self.program.bacteria_count();
        for bacteria in 0..bacteria_count {
            for person in 0..self.people {
                if !self.microbiomes.contains(person, bacteria) {
                    continue;
                }
                let acquired_day = self.microbiomes.acquired_day(person, bacteria);
                let event_seed = seed
                    ^ (self.global_start as u64 + person as u64)
                        .wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                    ^ (bacteria as u64).wrapping_mul(0x5899_65CC_7537_4CC3)
                    ^ u64::from(microbiome_legacy_seed_acquisition_day(acquired_day))
                        .wrapping_mul(0xD6E8_FD93_3C8D_4F13)
                    ^ 0xA0F2_EE88_DA4D_0E55;
                let due = self.microbiome_clearance_program.schedule_on_or_after(
                    bacteria,
                    acquired_day,
                    first_day,
                    event_seed,
                );
                self.schedule_microbiome_clearance(person, bacteria, due, first_day);
            }
        }
        self.microbiome_clearance_initialized = true;
    }

    fn collect_microbiome_dynamic_people(&mut self) -> Vec<u32> {
        let mut people = std::mem::take(&mut self.microbiome_dynamic_scratch);
        people.clear();
        self.microbiome_dynamic_words.fill(0);
        for &person in self
            .treatments
            .active_people()
            .iter()
            .chain(self.care_population.hospitalized_people())
        {
            let person_idx = person as usize;
            self.microbiome_dynamic_words[person_idx / u64::BITS as usize] |=
                1u64 << (person_idx % u64::BITS as usize);
        }
        for (word_idx, &word) in self.microbiome_dynamic_words.iter().enumerate() {
            let mut remaining = word;
            while remaining != 0 {
                let bit = remaining.trailing_zeros() as usize;
                people.push((word_idx * u64::BITS as usize + bit) as u32);
                remaining &= remaining - 1;
            }
        }
        people
    }

    #[inline(always)]
    fn microbiome_person_is_dynamic(&self, person: usize) -> bool {
        self.microbiome_dynamic_words[person / u64::BITS as usize]
            & (1u64 << (person % u64::BITS as usize))
            != 0
    }

    fn initialize_microbiome_resistance_calendar(&mut self, first_day: u64, seed: u64) {
        if self.microbiome_resistance_initialized {
            return;
        }
        let dynamic_people = self.collect_microbiome_dynamic_people();
        let bacteria_count = self.program.bacteria_count();
        #[cfg(feature = "v3-versioned-pair-events")]
        for person in 0..self.people {
            self.microbiome_resistance_context_by_person[person] = microbiome_resistance_context(
                self.treatments.active_generation(person),
                self.care_population.is_hospitalized(person),
            );
        }
        for bacteria in 0..bacteria_count {
            for person in 0..self.people {
                if !self.microbiomes.contains(person, bacteria) {
                    continue;
                }
                // Check the stored host mask before initializing the calendar.
                repair_microbiome_stored_record(
                    &self.program,
                    &mut self.microbiomes,
                    &mut self.microbiome_genotypes,
                    &mut self.hgt_donor_index,
                    &self.acquisition_population,
                    person,
                    bacteria,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    MicrobiomeRepairSchedule::CallerInstallsImmediate,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_wheel,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_dirty_pairs,
                );
                let active_drugs = self.treatments.active_mask(person);
                let hospitalized = self.care_population.is_hospitalized(person);
                let context = microbiome_resistance_context(
                    self.treatments.active_generation(person),
                    hospitalized,
                );
                let mask = self.microbiomes.mask(person, bacteria);
                let due = self
                    .resistance_program
                    .schedule_microbiome_transition_on_or_after(
                        bacteria,
                        mask,
                        active_drugs,
                        hospitalized,
                        first_day,
                        microbiome_resistance_event_seed(
                            seed,
                            first_day,
                            self.global_start + person,
                            bacteria,
                        ),
                    );
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                {
                    self.microbiomes
                        .set_resistance_context(person, bacteria, context);
                    self.microbiomes.set_reversion_due(person, bacteria, due);
                    if !self.microbiome_person_is_dynamic(person) {
                        self.microbiome_resistance_wheel.schedule(
                            microbiome_pair(person, bacteria, bacteria_count),
                            due,
                            first_day,
                        );
                    }
                }
                #[cfg(feature = "v3-versioned-pair-events")]
                {
                    let _ = context;
                    self.schedule_microbiome_resistance(person, bacteria, due, first_day);
                }
            }
        }
        self.microbiome_dynamic_people = dynamic_people;
        self.microbiome_resistance_initialized = true;
    }

    #[cfg(any(test, debug_assertions))]
    fn assert_clinical_aggregates(&self) {
        // This is the end-of-run checkpoint. Ordinary pending entries come
        // from the final day's positive down-crossings and must still name
        // living septic owners. The next onset drain separately handles
        // defensive stale keys; tests inject and drain those before checking
        // invariants, rather than weakening this checkpoint or doing an
        // O(pending) prune at every canonical removal.
        for &(person, bacteria) in &self.pending_lingering_sepsis_clears {
            assert!(person < self.people && bacteria < self.infections.len());
            let reference = self
                .person_infections
                .find_bacteria(person, bacteria)
                .expect("pending sepsis clear must resolve at the invariant checkpoint");
            let record = reference.record as usize;
            let infection = &self.infections[bacteria];
            assert_eq!(infection.person[record] as usize, person);
            assert_eq!(self.alive_by_person[person], 1);
            assert!(infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0);
            assert!(infection.level[record] > 0.0 && infection.level[record] <= INFECTION_EPS);
            assert!(self.sepsis_infections_by_person[person] > 0);
            assert!(self.sepsis_records_by_bacteria[bacteria] > 0);
            assert!(self.sepsis_people > 0);
        }
        self.care_population
            .assert_invariants(&self.age_days_at_anchor_by_person);
        self.microbiomes.assert_invariants();
        self.person_infections.assert_invariants();
        self.treatments.assert_invariants();
        self.post_infection_evaluations.assert_invariants();
        self.treatment_initiation_index.assert_invariants();
        self.mortality_population.assert_invariants();
        self.toxicity_mortality.assert_invariants();
        self.age_transition_scheduler
            .assert_invariants(&self.alive_by_person);
        self.birth_calendar.assert_invariants(&self.alive_by_person);
        self.immunodeficiency_scheduler
            .assert_invariants(&self.alive_by_person);
        self.travel_population.assert_invariants();
        assert_eq!(
            self.person_infections.len(),
            self.infections
                .iter()
                .map(InfectionSlab::len)
                .sum::<usize>()
        );
        assert_eq!(
            self.symptomatic_people,
            self.symptomatic_infections_by_person
                .iter()
                .filter(|&&count| count != 0)
                .count()
        );
        assert_eq!(
            self.sepsis_people,
            self.sepsis_infections_by_person
                .iter()
                .filter(|&&count| count != 0)
                .count()
        );
        assert_eq!(
            self.active_infections_by_person
                .iter()
                .map(|&count| count as usize)
                .sum::<usize>(),
            self.infections
                .iter()
                .map(InfectionSlab::len)
                .sum::<usize>()
        );
        // Recount both active populations directly from the slabs. One includes every
        // bacterium above the threshold and the other uses only the general clinical
        // scope.
        let (above_eps, clinical_above_eps) = self.infections.iter().enumerate().fold(
            (0usize, 0usize),
            |(above, clinical), (bacteria_idx, infection)| {
                let records_above = infection
                    .level
                    .iter()
                    .filter(|&&level| level > INFECTION_EPS)
                    .count();
                (
                    above + records_above,
                    clinical
                        + usize::from(
                            self.program
                                .included_in_clinical_population_summary(bacteria_idx),
                        ) * records_above,
                )
            },
        );
        assert_eq!(
            self.active_above_eps_infections_by_person
                .iter()
                .map(|&count| count as usize)
                .sum::<usize>(),
            above_eps,
            "the all-bacteria above-EPS count must match the slab projection"
        );
        assert_eq!(
            self.active_clinical_infections_by_person
                .iter()
                .map(|&count| count as usize)
                .sum::<usize>(),
            clinical_above_eps,
            "the general-clinical above-EPS count must match the slab projection"
        );
        let mut severe_by_person = vec![0u8; self.people];
        let mut serious_by_person = vec![0u8; self.people];
        let mut identified_by_person = vec![0u8; self.people];
        let mut identified_by_bacteria = vec![0u64; self.infections.len()];
        let mut resistance_tested_by_bacteria = vec![0u64; self.infections.len()];
        let mut diagnostic_records = 0usize;
        let mut diagnostic_slot_seen = vec![false; self.diagnostics.initiated_day.len()];
        for (bacteria_idx, infection) in self.infections.iter().enumerate() {
            infection.assert_tracking_invariants();
            assert_eq!(
                self.symptomatic_records_by_bacteria[bacteria_idx],
                infection
                    .clinical_flags
                    .iter()
                    .filter(|&&flags| flags & INFECTION_CLINICAL_SYMPTOMATIC != 0)
                    .count()
            );
            assert_eq!(
                self.sepsis_records_by_bacteria[bacteria_idx],
                infection
                    .clinical_flags
                    .iter()
                    .filter(|&&flags| flags & INFECTION_CLINICAL_SEPSIS != 0)
                    .count()
            );
            assert_eq!(infection.course.len(), infection.len());
            for (record, &flags) in infection.clinical_flags.iter().enumerate() {
                let link = infection.person_link[record];
                assert_ne!(link, NO_PERSON_INFECTION_LINK);
                let reference = self.person_infections.get(link);
                assert_eq!(reference.person, infection.person[record]);
                assert_eq!(reference.bacteria as usize, bacteria_idx);
                assert_eq!(reference.record as usize, record);
                let person = infection.person[record] as usize;
                if flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0 {
                    let person = infection.person[record] as usize;
                    severe_by_person[person] = severe_by_person[person].saturating_add(1);
                }
                if flags & INFECTION_SERIOUS_RESISTANCE != 0 {
                    let person = infection.person[record] as usize;
                    serious_by_person[person] = serious_by_person[person].saturating_add(1);
                    let diagnostic_slot = infection.diagnostic_slot[record];
                    assert_ne!(diagnostic_slot, NO_DIAGNOSTIC_SLOT);
                    assert!(self.diagnostics.result_profile(diagnostic_slot).is_valid());
                }
                let diagnostic_slot = infection.diagnostic_slot[record];
                if diagnostic_slot != NO_DIAGNOSTIC_SLOT {
                    identified_by_person[person] = identified_by_person[person].saturating_add(1);
                    identified_by_bacteria[bacteria_idx] += 1;
                    // Result-ready means a completed panel (valid result
                    // profile), never mere initiation — current-v1
                    // `ed0243b4` `test_for_resistance`.
                    if self.diagnostics.result_profile(diagnostic_slot).is_valid() {
                        resistance_tested_by_bacteria[bacteria_idx] += 1;
                    }
                    let slot = diagnostic_slot as usize;
                    assert!(slot < diagnostic_slot_seen.len());
                    assert!(!diagnostic_slot_seen[slot]);
                    diagnostic_slot_seen[slot] = true;
                    assert_eq!(
                        flags & INFECTION_RESISTANCE_RESULT_READY != 0,
                        self.diagnostics.result_profile(diagnostic_slot).is_valid()
                    );
                    let result_profile = self.diagnostics.result_profile(diagnostic_slot);
                    if result_profile.is_valid() {
                        assert_eq!(
                            flags & INFECTION_SERIOUS_RESISTANCE != 0,
                            self.testing_program.result_has_serious_resistance(
                                bacteria_idx,
                                self.infection_genotypes
                                    .profile(bacteria_idx, result_profile),
                                self.diagnostics.result_error_mask(diagnostic_slot),
                            )
                        );
                    }
                    diagnostic_records += 1;
                } else {
                    assert_eq!(flags & INFECTION_RESISTANCE_RESULT_READY, 0);
                }
            }
        }
        assert_eq!(
            severe_by_person,
            self.severe_symptomatic_infections_by_person
        );
        assert_eq!(
            serious_by_person,
            self.serious_resistance_infections_by_person
        );
        assert_eq!(identified_by_person, self.identified_infections_by_person);
        if self.collect_testing_summary {
            assert_eq!(identified_by_bacteria, self.identified_records_by_bacteria);
            assert_eq!(
                resistance_tested_by_bacteria,
                self.resistance_tested_records_by_bacteria
            );
        } else {
            assert!(self
                .identified_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
            assert!(self
                .resistance_tested_records_by_bacteria
                .iter()
                .all(|&count| count == 0));
        }
        assert_eq!(diagnostic_records, self.diagnostics.active_records());
        for person in 0..self.people {
            if self.alive_by_person[person] == 0 {
                if self.death_day_by_person[person] == u32::MAX {
                    assert_eq!(self.death_cause_by_person[person], DEATH_CAUSE_NONE);
                } else {
                    assert_ne!(self.death_cause_by_person[person], DEATH_CAUSE_NONE);
                }
                assert_eq!(self.active_infections_by_person[person], 0);
                assert_eq!(self.symptomatic_infections_by_person[person], 0);
                assert_eq!(self.identified_infections_by_person[person], 0);
                assert_eq!(self.sepsis_infections_by_person[person], 0);
                assert_eq!(self.severe_symptomatic_infections_by_person[person], 0);
                assert_eq!(self.serious_resistance_infections_by_person[person], 0);
                continue;
            }
            assert_eq!(
                self.care_population.is_hospitalized(person),
                self.acquisition_population.context(person).in_hospital
            );
        }
    }

    /// # Safety
    ///
    /// Callers must be the unique logical owner of this shard's worker slot
    /// for the exchange phase being prepared, and the previous pending
    /// exchange must have completed so no prior-phase pair read still
    /// overlaps this scratch overwrite.
    unsafe fn prepare_profile_reservoir(&self, fresh_seed: u64) {
        // SAFETY: the caller's ownership contract above.
        unsafe {
            self.profile_exchange.prepare_worker(
                self.worker_id,
                self.pre_rule_profile_observations.iter().copied(),
                fresh_seed,
            );
        }
    }

    fn profile_observations(&self) -> impl Iterator<Item = ProfileObservation> + '_ {
        self.infections
            .iter()
            .enumerate()
            .flat_map(move |(bacteria_idx, infections)| {
                (0..infections.len()).filter_map(move |record| {
                    // As in simulation.rs:4425-4522, publish resistance and profile
                    // observations only at `level > INFECTION_EPS`. A lingering record
                    // retains its physical genotype without contributing to the active
                    // reservoir.
                    if !(infections.level[record] > INFECTION_EPS) {
                        return None;
                    }
                    let context = self
                        .acquisition_population
                        .context(infections.person[record] as usize);
                    // Filter the mask by host eligibility before publication so the
                    // reservoir's mechanism set, resistance classification and annual
                    // peaks use only eligible bits.
                    let mask = sanitize_acquired_profile(
                        &self.program,
                        &self.acquisition_program,
                        bacteria_idx,
                        infections.majority_mask[record],
                    );
                    debug_assert_eq!(
                        mask & !self.program.host_eligible_mechanism_mask(bacteria_idx),
                        0,
                        "published reservoir profile escapes the host-eligible mechanism mask"
                    );
                    Some(ProfileObservation {
                        region: context.region,
                        bacteria: bacteria_idx as u8,
                        hospital: context.in_hospital,
                        mask,
                    })
                })
            })
    }

    /// Current-upstream episode-ownership rule (`UCL/amr` 2e75f430): every
    /// positive infection record blocks reacquisition, including a clinically
    /// inactive record at or below `INFECTION_EPS`. Generation and apply both
    /// consume this canonical classification so they cannot diverge.
    fn infection_episode_present_predicate(&self) -> impl Fn(u8, u32) -> bool + '_ {
        |bacteria: u8, person: u32| {
            matches!(
                self.classify_acquisition_pair(bacteria as usize, person as usize),
                AcquisitionPairClassification::Active
                    | AcquisitionPairClassification::Lingering { .. }
            )
        }
    }

    /// Classify a person/bacterium pair from its canonical owner. Generation calls this
    /// through `infection_episode_present_predicate` and application calls it directly,
    /// so the blocking rule stays consistent.
    fn classify_acquisition_pair(
        &self,
        bacteria_idx: usize,
        person: usize,
    ) -> AcquisitionPairClassification {
        match self.person_infections.find_bacteria(person, bacteria_idx) {
            None => AcquisitionPairClassification::Fresh,
            Some(reference) => {
                if self.infections[bacteria_idx].level[reference.record as usize] > INFECTION_EPS {
                    AcquisitionPairClassification::Active
                } else {
                    AcquisitionPairClassification::Lingering {
                        #[cfg(test)]
                        record: reference.record as usize,
                    }
                }
            }
        }
    }

    /// Whether an existing positive infection episode freezes the same
    /// person/bacterium carriage lifecycle for the current day. The compact
    /// acquisition bit is the hot-path authority; debug builds prove it stays
    /// identical to canonical slab ownership.
    #[inline]
    fn infection_episode_blocks_carriage(&self, person: usize, bacteria: usize) -> bool {
        let blocked = self.acquisition_population.is_infected(bacteria, person);
        debug_assert_eq!(
            blocked,
            self.person_infections
                .find_bacteria(person, bacteria)
                .is_some(),
            "v3 infection-present bit diverged from canonical episode ownership"
        );
        blocked
    }

    /// Resume carriage event scheduling on the day after an infection episode
    /// retires. Carriage had no acquisition, clearance, or resistance draw on
    /// frozen days, so a fresh future schedule is sampled rather than holding
    /// a missed success for deterministic execution after the episode ends.
    fn resume_carriage_after_infection_episode(
        &mut self,
        person: usize,
        bacteria: usize,
        timestep: u64,
        seed: u64,
    ) {
        if !self.microbiomes.contains(person, bacteria) {
            return;
        }
        debug_assert!(!self.infection_episode_blocks_carriage(person, bacteria));
        let first_eligible_day = timestep.saturating_add(1);
        if self.microbiome_clearance {
            let acquired_day = self.microbiomes.acquired_day(person, bacteria);
            let clearance_seed = seed
                ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
                ^ (self.global_start as u64 + person as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
                ^ (bacteria as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
                ^ 0x91E1_0DA5_C79E_7B1D;
            let due = self.microbiome_clearance_program.schedule_on_or_after(
                bacteria,
                acquired_day,
                first_eligible_day,
                clearance_seed,
            );
            self.schedule_microbiome_clearance(person, bacteria, due, timestep);
        }

        let active_drugs = self.treatments.active_mask(person);
        let hospitalized = self.care_population.is_hospitalized(person);
        let mask = self.microbiomes.mask(person, bacteria);
        let resistance_seed =
            microbiome_resistance_event_seed(seed, timestep, self.global_start + person, bacteria)
                ^ 0x73D5_1AB7_6E09_C842;
        let due = self
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                bacteria,
                mask,
                active_drugs,
                hospitalized,
                first_eligible_day,
                resistance_seed,
            );
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        self.microbiomes.set_resistance_context(
            person,
            bacteria,
            microbiome_resistance_context(self.treatments.active_generation(person), hospitalized),
        );
        self.schedule_microbiome_resistance(person, bacteria, due, timestep);
    }

    /// Converts the mutable microbiome group membership into the compact
    /// canonical snapshot only when the route that consumes that snapshot is
    /// usable for this timestep. Before the sanitation term stabilizes at day
    /// 7300, acquisition deliberately retains the mutable membership required
    /// by the scalar fallback.
    fn activate_canonical_acquisition_snapshot_if_supported(&mut self, timestep: u64) {
        if !self.acquisition_canonical_group_snapshot
            || self
                .acquisition_population
                .canonical_microbiome_groups_enabled()
        {
            return;
        }
        let canonical_route_supported = self.acquisition_decomposition
            && self.acquisition_native_traversal_avx512
            && self.acquisition_quad_traversal_avx512
            && self.acquisition_native_postprocess_avx512
            && self.microbiome_clearance
            && self.acquisition_clearance_lower_bound;
        if canonical_route_supported
            && self
                .acquisition_envelopes
                .shared_decomposition_bounds(&self.acquisition_program, timestep)
                .is_some()
        {
            self.acquisition_population
                .enable_canonical_microbiome_groups();
        }
    }

    #[cfg(test)]
    fn apply_acquisition_events(&mut self, timestep: u64, seed: u64) -> AcquisitionApplyReport {
        // Keep the acquisition-only seam used by focused phase tests and
        // helpers. Production uses the method below so microbiome progression
        // can occur between the already-generated carriage and infection
        // transactions, matching official v1's rule order.
        self.apply_acquisition_events_internal(timestep, seed, None)
    }

    fn apply_acquisition_events_with_clearance_prefetch(
        &mut self,
        timestep: u64,
        seed: u64,
        clearance_prefetch_distance: usize,
    ) -> AcquisitionApplyReport {
        self.apply_acquisition_events_internal(timestep, seed, Some(clearance_prefetch_distance))
    }

    fn apply_acquisition_events_internal(
        &mut self,
        timestep: u64,
        seed: u64,
        clearance_prefetch_distance: Option<usize>,
    ) -> AcquisitionApplyReport {
        // Validate the acquisition day before consuming forced events, generating events,
        // updating summaries, timings or reports, or applying any event.
        let acquired_day = acquisition_day_from_timestep(timestep);
        // A direct shard call must also reject a day outside the post-infection
        // scheduling horizon before consuming forced lists or mutating either
        // compartment. Check the acquisition representation first so its error takes
        // precedence.
        validate_infection_start_day(timestep, self.post_infection_evaluations.evaluation_days());
        // In tests, supplying either forced event list replaces generation for both
        // types. An empty list produces no events of its type. Each supplied event still
        // goes through the normal sampling, prevention, clearance, commit and counter
        // updates.
        #[cfg(test)]
        let forced_microbiome_events = std::mem::take(&mut self.forced_microbiome_events_for_test);
        #[cfg(test)]
        let forced_infection_events = std::mem::take(&mut self.forced_infection_events_for_test);
        // Infection risk depends on carriage at the start of the bacterium's
        // update. Generate candidates before applying same-day carriage events.
        let infection_generation_start = self.acquisition_stage_timing.then(Instant::now);
        let mut infection_events = std::mem::take(&mut self.infection_acquisition_events);
        #[cfg(test)]
        let forced_mode =
            !forced_microbiome_events.is_empty() || !forced_infection_events.is_empty();
        #[cfg(test)]
        if forced_mode {
            infection_events.clear();
            infection_events.extend_from_slice(&forced_infection_events);
        }
        let mut infection_report = {
            let infection_episode_present = self.infection_episode_present_predicate();
            #[cfg(test)]
            {
                if forced_mode {
                    AcquisitionGenerationReport {
                        events: forced_infection_events.len() as u64,
                        ..Default::default()
                    }
                } else {
                    self.acquisition_population.generate_infection_events(
                        &self.acquisition_program,
                        &self.acquisition_envelopes,
                        timestep,
                        seed ^ 0x1319_8A2E_0370_7344,
                        &mut infection_events,
                        &infection_episode_present,
                        self.acquisition_expected_hazard_bacteria,
                    )
                }
            }
            #[cfg(not(test))]
            {
                self.acquisition_population.generate_infection_events(
                    &self.acquisition_program,
                    &self.acquisition_envelopes,
                    timestep,
                    seed ^ 0x1319_8A2E_0370_7344,
                    &mut infection_events,
                    &infection_episode_present,
                    self.acquisition_expected_hazard_bacteria,
                )
            }
        };
        // An independent, sparse opportunity after symptomatic recovery. Never
        // submit the same person twice, and preserve the ordinary prevention,
        // profile and ownership checks for accepted new acquisitions.
        for p in self
            .cdi
            .challenges(seed, |p| self.acquisition_population.disruption(p))
        {
            let person = p as usize;
            if self.alive_by_person[person] == 0 {
                continue;
            }
            if let Some(r) = self.person_infections.find_bacteria(person, cdi::CDI) {
                let inf = &mut self.infections[cdi::CDI];
                let i = r.record as usize;
                if inf.level[i] > INFECTION_EPS && !inf.ill(i) && inf.course[i].immune_controlled {
                    inf.course[i].immune_controlled = false;
                }
                continue;
            }
            if infection_events
                .iter()
                .any(|e| e.person == p && e.bacteria as usize == cdi::CDI)
            {
                continue;
            }
            let stream =
                splitmix64(seed ^ (self.global_start + person) as u64 ^ 0x65ba_31c7_af0c_998e);
            infection_events.push(AcquisitionEvent::recurrent_cdi(
                p,
                self.acquisition_population.context(person),
                stream,
            ));
            infection_report.events += 1;
        }
        // S26-S29 use the v1 pre-rule carriage snapshot. Same-day microbiome events may
        // change the carriage observed by S53/S54 at acquisition. For retained output,
        // preserve the earlier bit outside the event's checksum-position and treatment
        // fields. It never affects random draws.
        if self.daily_summary.enabled() || self.acquisition_expected_hazard_bacteria.is_some() {
            let hazard_target = self.acquisition_expected_hazard_bacteria;
            for event in &mut infection_events {
                // When retained output is enabled the bit is frozen exactly as
                // before. In an instrument-only run the bit is frozen for the
                // target bacterium alone so the gate telemetry can label
                // cells with the same pre-rule carriage the generation-side
                // strata used; metadata bits feed no RNG, state, or counter.
                if self.daily_summary.enabled() || hazard_target == Some(event.bacteria as usize) {
                    event.freeze_preexisting_carrier(
                        self.acquisition_population
                            .has_microbiome(event.bacteria as usize, event.person as usize),
                    );
                }
            }
        }
        let infection_generation_elapsed =
            infection_generation_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());

        let microbiome_generation_start = self.acquisition_stage_timing.then(Instant::now);
        let mut microbiome_events = std::mem::take(&mut self.microbiome_acquisition_events);
        let mut microbiome_masks = std::mem::take(&mut self.microbiome_acquisition_masks);
        microbiome_masks.clear();
        #[cfg(test)]
        let microbiome_events_forced = forced_mode;
        #[cfg(test)]
        if microbiome_events_forced {
            microbiome_events.clear();
            microbiome_events.extend_from_slice(&forced_microbiome_events);
        }
        let run_generation = {
            #[cfg(test)]
            {
                !microbiome_events_forced
            }
            #[cfg(not(test))]
            {
                true
            }
        };
        let mut native_baseline_clearance = None;
        let mut native_full_evaluations = 0u64;
        let diagnostic_checksum = acquisition_diagnostic_checksum_enabled();
        // B16 records carriage incorporation immediately after archive sampling and
        // before either same-day clearance decision. Only retained rows need this
        // observation when persistence can contribute. Leave native postprocessing
        // unchanged on other days.
        let retained_persistence_observation =
            self.daily_summary.enabled() && self.profile_exchange.local_persistence_active();
        let mut generated_microbiome_report = AcquisitionGenerationReport::default();
        if run_generation {
            self.activate_canonical_acquisition_snapshot_if_supported(timestep);
            let canonical_group_snapshot = self
                .acquisition_population
                .canonical_microbiome_groups_enabled();
            let use_native_postprocess = self.acquisition_native_postprocess_avx512
                && self.acquisition_native_traversal_avx512
                && self.microbiome_clearance
                && self.acquisition_clearance_lower_bound;
            generated_microbiome_report = if self.acquisition_decomposition {
                let bounds_match = self
                    .acquisition_decomposition_bounds
                    .as_ref()
                    .is_some_and(|bounds| bounds.matches(&self.acquisition_program, timestep));
                if !bounds_match {
                    self.acquisition_decomposition_bounds = self
                        .acquisition_envelopes
                        .shared_decomposition_bounds(&self.acquisition_program, timestep);
                }
                if let Some(bounds) = self.acquisition_decomposition_bounds.as_deref() {
                    if self.acquisition_native_traversal_avx512 {
                        if use_native_postprocess {
                            self.microbiome_acquisition_on_drug_words.fill(0);
                            if self.daily_summary.enabled() {
                                for person in self.treatments.activity_people_over_level(0.1) {
                                    let person = person as usize;
                                    self.microbiome_acquisition_on_drug_words[person / 64] |=
                                        1u64 << (person % 64);
                                }
                            }
                            let baseline = AcquisitionBaselineClearanceInput {
                                activity_locators: self.treatments.activity_snapshot_locators(),
                                current_drug_masks: self.treatments.current_masks(),
                                acquisition_on_drug_words: &self
                                    .microbiome_acquisition_on_drug_words,
                                probabilities: &self.microbiome_acquisition_clearance_probabilities,
                                checksum_initial: 0x510E_527F_ADE6_82D1,
                                diagnostic_checksum,
                                retain_baseline_cleared_for_observation:
                                    retained_persistence_observation,
                            };
                            // The native full-evaluation kernel resolves masks internally
                            // and cannot apply local persistence or carry the sample's
                            // provenance. If persistence can fire, resolve masks on the
                            // scalar path while keeping native event generation. Read the
                            // same exchange settings as the sampler so the route and the
                            // sampling decision agree.
                            let use_full_evaluation = self.acquisition_quad_traversal_avx512
                                && self.acquisition_native_full_evaluation
                                && !self.profile_exchange.local_persistence_active()
                                && self.treatments.activity_snapshot_native_compatible();
                            let (report, baseline_report) = if use_full_evaluation {
                                let profile = self.profile_exchange.uniform_sampling_view();
                                let exposures = self.treatments.activity_snapshot_exposures();
                                let (resistance_selectors, resistance_offsets, resistance_values) =
                                    self.program.canonical_microbiome_resistance_lookup();
                                let full_evaluation = AcquisitionFullEvaluationInput {
                                    profile_lengths: profile.lengths,
                                    profile_masks: profile.masks,
                                    profile_row_capacity: profile.row_capacity,
                                    profile_bacteria_count: profile.bacteria_count,
                                    profile_region_count: profile.region_count,
                                    activity_exposures: exposures.as_ptr().cast::<u8>(),
                                    activity_exposure_count: exposures.len(),
                                    pair_potency: self.program.pair_potency(),
                                    resistance_selectors,
                                    resistance_offsets,
                                    resistance_values,
                                    clearance_base_log_odds: self
                                        .program
                                        .bacteria_microbiome_clearance_base_log_odds(),
                                    carriage_duration_log_odds_coefficient: self
                                        .program
                                        .carriage_duration_log_odds_coefficient(),
                                    carriage_duration_max_log_odds_effect: self
                                        .program
                                        .carriage_duration_max_log_odds_effect(),
                                    antibiotic_log_odds_per_unit_activity: self
                                        .program
                                        .antibiotic_clearance_log_odds_per_unit_activity(),
                                    max_resistance_level: self.program.max_resistance_level(),
                                    drug_count: self.program.drug_count(),
                                };
                                self.acquisition_population
                                .generate_microbiome_events_decomposed_native_quad_traversal_avx512_fully_evaluated(
                                    &self.acquisition_program,
                                    bounds,
                                    timestep,
                                    seed,
                                    &mut self.microbiome_acquisition_native_scratch,
                                    canonical_group_snapshot,
                                    &baseline,
                                    &full_evaluation,
                                    &mut microbiome_events,
                                    &mut microbiome_masks,
                                )
                            } else if self.acquisition_quad_traversal_avx512 {
                                self.acquisition_population
                                .generate_microbiome_events_decomposed_native_quad_traversal_avx512_postprocessed(
                                    &self.acquisition_program,
                                    bounds,
                                    timestep,
                                    seed,
                                    &mut self.microbiome_acquisition_native_scratch,
                                    canonical_group_snapshot,
                                    &baseline,
                                    &mut microbiome_events,
                                )
                            } else {
                                self.acquisition_population
                                .generate_microbiome_events_decomposed_native_traversal_avx512_postprocessed(
                                    &self.acquisition_program,
                                    bounds,
                                    timestep,
                                    seed,
                                    &mut self.microbiome_acquisition_native_scratch,
                                    &baseline,
                                    &mut microbiome_events,
                                )
                            };
                            // Use the kernel result to count which path actually ran.
                            let native_full_evaluation = baseline_report.fully_evaluated;
                            if baseline_report.applied {
                                native_baseline_clearance = Some(baseline_report);
                            }
                            native_full_evaluations += u64::from(native_full_evaluation);
                            report
                        } else {
                            self.acquisition_population
                                .generate_microbiome_events_decomposed_native_traversal_avx512(
                                    &self.acquisition_program,
                                    bounds,
                                    timestep,
                                    seed,
                                    &mut self.microbiome_acquisition_native_scratch,
                                    &mut microbiome_events,
                                )
                        }
                    } else if self.acquisition_cross_group_avx512 {
                        self.acquisition_population
                            .generate_microbiome_events_decomposed_cross_group_avx512(
                                &self.acquisition_program,
                                bounds,
                                timestep,
                                seed,
                                self.acquisition_vector_candidates,
                                &mut microbiome_events,
                            )
                    } else {
                        self.acquisition_population
                            .generate_microbiome_events_decomposed(
                                &self.acquisition_program,
                                bounds,
                                timestep,
                                seed,
                                &mut microbiome_events,
                            )
                    }
                } else {
                    self.acquisition_population.generate_microbiome_events(
                        &self.acquisition_program,
                        &self.acquisition_envelopes,
                        timestep,
                        seed,
                        &mut microbiome_events,
                    )
                }
            } else {
                self.acquisition_population.generate_microbiome_events(
                    &self.acquisition_program,
                    &self.acquisition_envelopes,
                    timestep,
                    seed,
                    &mut microbiome_events,
                )
            };
        }
        let microbiome_report = {
            #[cfg(test)]
            {
                if microbiome_events_forced {
                    AcquisitionGenerationReport {
                        events: forced_microbiome_events.len() as u64,
                        ..Default::default()
                    }
                } else {
                    generated_microbiome_report
                }
            }
            #[cfg(not(test))]
            {
                generated_microbiome_report
            }
        };
        let microbiome_generation_elapsed =
            microbiome_generation_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());
        let microbiome_evaluation_start = self.acquisition_stage_timing.then(Instant::now);
        let baseline_postprocessed = native_baseline_clearance.is_some();
        let native_fully_evaluated = native_baseline_clearance
            .as_ref()
            .is_some_and(|report| report.fully_evaluated);
        debug_assert!(!native_fully_evaluated || microbiome_masks.len() == microbiome_events.len());
        let mut microbiome_treated_events = native_baseline_clearance
            .as_ref()
            .map_or(0, |report| report.treated_events);
        let mut treated_baseline_clearances = native_baseline_clearance
            .as_ref()
            .map_or(0, |report| report.treated_clearances);
        let mut same_day_microbiome_clearances = native_baseline_clearance
            .as_ref()
            .map_or(0, |report| report.clearances);
        let mut same_day_treated_microbiome_clearances = native_baseline_clearance
            .as_ref()
            .map_or(treated_baseline_clearances, |report| {
                report.treated_clearances + report.treatment_clearances
            });
        let mut local_persistence_incorporations_carriage = 0u64;
        let mut local_persistence_sample_hits_carriage = 0u64;
        let mut checksum = if diagnostic_checksum {
            native_baseline_clearance
                .as_ref()
                .map_or(0x510E_527F_ADE6_82D1, |report| report.checksum)
        } else {
            0
        };
        let checksum_operation_count = native_baseline_clearance
            .as_ref()
            .map_or(0, |report| report.checksum_operation_count);
        self.microbiome_acquisition_summary_preaggregated = false;
        if let Some(report) = native_baseline_clearance.as_ref() {
            self.daily_summary.record_microbiome_acquisition_counts(
                &report.acquisitions_by_bacteria,
                &report.on_drug_acquisitions_by_bacteria,
            );
            self.microbiome_acquisition_summary_preaggregated = true;
            for bacteria_idx in 0..self.program.bacteria_count() {
                self.daily_summary.record_microbiome_clearance_counts(
                    bacteria_idx,
                    report.clearances_by_bacteria[bacteria_idx],
                    report.current_drug_clearances_by_bacteria[bacteria_idx],
                );
            }
        }
        let mut pending = std::mem::take(&mut self.pending_microbiome_acquisitions);
        pending.clear();
        #[cfg(not(test))]
        let direct_microbiome_commit = acquisition_direct_microbiome_commit_enabled();
        #[cfg(test)]
        let direct_microbiome_commit = self
            .acquisition_direct_microbiome_commit_override_for_test
            .unwrap_or_else(acquisition_direct_microbiome_commit_enabled);
        let fused_new_pair_resistance = fused_new_pair_resistance_enabled();
        let prepared_acquisition_context = prepared_acquisition_context_enabled();
        let insert_prefetch_distance = acquisition_insert_prefetch_distance();
        let insert_prefetch_occupancy = acquisition_insert_prefetch_occupancy_enabled();
        let poll_carrier_on_commit = !self.deferred_carrier_reconciliation;
        // The resolved transaction is the fused direct commit without the
        // carrier-flag poll. Only that commit takes it and its wider look-ahead:
        // deferred, queued and polling commits keep the addressed commit, as do
        // versioned pair events, whose schedules are owned by generation counters.
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let commit_resolved =
            direct_microbiome_commit && fused_new_pair_resistance && !poll_carrier_on_commit;
        #[cfg(feature = "v3-versioned-pair-events")]
        let commit_resolved = false;
        // Program storage is immutable for the shard lifetime. Cache its current
        // bacteria row so each exposure needs only one lane address and load.
        let pair_potency = self.program.pair_potency().as_ptr();
        let drug_count = self.program.drug_count();
        let mut potency_bacteria = usize::MAX;
        let mut pair_potency_row = std::ptr::null();
        for (event_index, &event) in microbiome_events.iter().enumerate() {
            if insert_prefetch_distance != 0 {
                if let Some(prefetch_event) =
                    microbiome_events.get(event_index + insert_prefetch_distance)
                {
                    self.microbiomes.prefetch_insert_pair(
                        prefetch_event.person as usize,
                        prefetch_event.bacteria as usize,
                    );
                    if insert_prefetch_occupancy {
                        self.microbiomes
                            .prefetch_insert_occupancy(prefetch_event.person as usize);
                    }
                    if commit_resolved {
                        #[cfg(not(feature = "v3-versioned-pair-events"))]
                        self.prefetch_new_microbiome_pair_resolved(
                            prefetch_event.person as usize,
                            prefetch_event.bacteria as usize,
                        );
                    }
                }
            }
            let bacteria_idx = event.bacteria as usize;
            if bacteria_idx != potency_bacteria {
                debug_assert!(bacteria_idx < self.program.bacteria_count());
                pair_potency_row = unsafe { pair_potency.add(bacteria_idx * drug_count) };
                potency_bacteria = bacteria_idx;
            }
            let person = event.person as usize;
            debug_assert!(!self
                .acquisition_population
                .has_microbiome(bacteria_idx, person));
            // The generator's blocked-pair bitset excludes these events on
            // every production route. Recheck at the writer so forced tests
            // and any future alternate generator cannot mutate a frozen pair.
            if self.infection_episode_blocks_carriage(person, bacteria_idx) {
                continue;
            }
            let context = if prepared_acquisition_context {
                event.context()
            } else {
                self.acquisition_population.context(person)
            };
            debug_assert_eq!(event.context(), self.acquisition_population.context(person));
            // Observe B16 before baseline and treatment-dependent clearance. Sampling
            // uses a stateless key. Reuse this result if acquisition survives so the
            // observation changes neither the random stream nor the final state.
            let retained_persistence_sample = retained_persistence_observation
                .then(|| self.sample_microbiome_acquisition_mask(event, context));
            if retained_persistence_sample.is_some_and(|(_, from_persistence)| from_persistence) {
                local_persistence_sample_hits_carriage += 1;
                local_persistence_incorporations_carriage += 1;
                self.daily_summary
                    .add_scalar(DailyScalar::LocalPersistenceIncorporationsCarriage, 1);
            }
            if event.baseline_cleared_for_observation() {
                assert!(
                    retained_persistence_observation,
                    "native acquisition emitted an observation tag on a non-retained route"
                );
                assert!(
                    baseline_postprocessed,
                    "native acquisition observation tag requires applied baseline postprocessing"
                );
                assert!(
                    !native_fully_evaluated,
                    "native acquisition observation tag is incompatible with full evaluation"
                );
                // The native kernel already applied and accounted for this
                // exact baseline clearance. Its retained event exists only
                // to expose v1's earlier B16 observation seam; it must not
                // reach treatment evaluation or mutate model state.
                continue;
            }
            let treated = if baseline_postprocessed {
                event.treated()
            } else {
                !self
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
            };
            let treatment_exposures: &[TreatmentActivityExposure] =
                if treated && !native_fully_evaluated {
                    self.treatments.activity_exposures_for_person(person)
                } else {
                    &[]
                };
            if !baseline_postprocessed {
                microbiome_treated_events += u64::from(treated);
            }
            let clearance_draw = if self.microbiome_clearance
                && !native_fully_evaluated
                && (!baseline_postprocessed || treated)
            {
                splitmix64(
                    seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                        ^ (self.global_start as u64 + person as u64)
                            .wrapping_mul(0xD1B5_4A32_D192_ED03)
                        ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ 0x3C6E_F372_FE94_F82B,
                )
            } else {
                0
            };
            if !baseline_postprocessed
                && self.microbiome_clearance
                && (!treated || self.acquisition_clearance_lower_bound)
            {
                let probability = self.microbiome_clearance_program.probability(
                    bacteria_idx,
                    acquired_day,
                    timestep,
                );
                let draw = clearance_draw;
                if diagnostic_checksum {
                    checksum = checksum.rotate_left(11)
                        ^ probability.to_bits()
                        ^ draw.rotate_right((bacteria_idx % 63) as u32);
                }
                if unit_f64(draw) < probability {
                    same_day_microbiome_clearances += 1;
                    self.daily_summary
                        .record_microbiome_clearance(person, bacteria_idx);
                    if !treated {
                        continue;
                    }
                    treated_baseline_clearances += 1;
                    same_day_treated_microbiome_clearances += 1;
                    continue;
                }
            }

            let (mask, from_local_persistence) = if native_fully_evaluated {
                (microbiome_masks[event_index], false)
            } else if let Some(sample) = retained_persistence_sample {
                sample
            } else {
                self.sample_microbiome_acquisition_mask(event, context)
            };
            // Count a persistence hit when sampling occurs, before any subsequent
            // profile-dependent antibiotic clearance. On days without retained output,
            // baseline clearance may precede sampling. A hit does not imply that
            // acquisition completed.
            if retained_persistence_sample.is_none() && from_local_persistence {
                local_persistence_sample_hits_carriage += 1;
            }
            if !native_fully_evaluated && treated && self.microbiome_clearance {
                let antibiotic_log_odds = microbiome_antibiotic_activity_from_mask(
                    &self.program,
                    pair_potency_row,
                    treatment_exposures,
                    bacteria_idx,
                    mask,
                );
                let probability = if antibiotic_log_odds == 0.0 {
                    self.microbiome_clearance_program.probability(
                        bacteria_idx,
                        acquired_day,
                        timestep,
                    )
                } else {
                    microbiome_clearance_probability(
                        self.program.bacteria_microbiome_clearance_base_log_odds()[bacteria_idx],
                        acquired_day,
                        timestep,
                        self.program.carriage_duration_log_odds_coefficient(),
                        self.program.carriage_duration_max_log_odds_effect(),
                        antibiotic_log_odds,
                    )
                };
                let draw = clearance_draw;
                if diagnostic_checksum {
                    let checksum_term =
                        probability.to_bits() ^ draw.rotate_right((bacteria_idx % 63) as u32);
                    if baseline_postprocessed {
                        let remaining = checksum_operation_count
                            .wrapping_sub(1)
                            .wrapping_sub(u64::from(event.exact_checksum_position_mod64()))
                            & 63;
                        checksum ^= checksum_term.rotate_left(((11 * remaining) & 63) as u32);
                    } else {
                        checksum = checksum.rotate_left(11) ^ checksum_term;
                    }
                }
                if unit_f64(draw) < probability {
                    same_day_microbiome_clearances += 1;
                    same_day_treated_microbiome_clearances += 1;
                    self.daily_summary
                        .record_microbiome_clearance(person, bacteria_idx);
                    continue;
                }
            }
            let clearance_due = if self.microbiome_clearance {
                self.microbiome_clearance_program
                    .schedule_new_acquisition_after_today(
                        bacteria_idx,
                        acquired_day,
                        timestep.saturating_add(1),
                        event.stream ^ 0xA0F2_EE88_DA4D_0E55,
                    )
            } else {
                MICROBIOME_EVENT_UNSCHEDULED
            };
            if direct_microbiome_commit {
                let profile =
                    self.microbiome_genotypes
                        .activate_mask(&self.program, bacteria_idx, mask);
                if commit_resolved {
                    #[cfg(not(feature = "v3-versioned-pair-events"))]
                    self.commit_new_microbiome_pair_resolved(
                        person,
                        bacteria_idx,
                        mask,
                        profile,
                        acquired_day,
                        clearance_due,
                        timestep,
                        seed,
                        prepared_acquisition_context.then_some(treated || context.in_hospital),
                    );
                } else {
                    self.commit_microbiome_acquisition(
                        person,
                        bacteria_idx,
                        mask,
                        profile,
                        acquired_day,
                        clearance_due,
                        timestep,
                        seed,
                        poll_carrier_on_commit,
                        fused_new_pair_resistance,
                        prepared_acquisition_context.then_some(treated || context.in_hospital),
                    );
                }
                // Only a completed carriage acquisition counts as incorporation.
                if retained_persistence_sample.is_none() && from_local_persistence {
                    local_persistence_incorporations_carriage += 1;
                    self.daily_summary
                        .add_scalar(DailyScalar::LocalPersistenceIncorporationsCarriage, 1);
                }
            } else {
                pending.push(PendingMicrobiomeAcquisition {
                    mask,
                    person: event.person,
                    clearance_due,
                    profile: GenotypeProfileId::INVALID,
                    bacteria: event.bacteria,
                    resistance_dynamic: treated || context.in_hospital,
                    from_local_persistence,
                });
            }
        }
        let microbiome_evaluation_elapsed =
            microbiome_evaluation_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());

        let genotype_activation_start = self.acquisition_stage_timing.then(Instant::now);
        if !direct_microbiome_commit {
            for acquisition in &mut pending {
                acquisition.profile = self.microbiome_genotypes.activate_mask(
                    &self.program,
                    acquisition.bacteria as usize,
                    acquisition.mask,
                );
            }
        }
        let genotype_activation_elapsed =
            genotype_activation_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());
        let pair_commit_start = self.acquisition_stage_timing.then(Instant::now);
        if !direct_microbiome_commit {
            for acquisition in &pending {
                let person = acquisition.person as usize;
                let bacteria_idx = acquisition.bacteria as usize;
                self.commit_microbiome_acquisition(
                    person,
                    bacteria_idx,
                    acquisition.mask,
                    acquisition.profile,
                    acquired_day,
                    acquisition.clearance_due,
                    timestep,
                    seed,
                    poll_carrier_on_commit,
                    fused_new_pair_resistance,
                    prepared_acquisition_context.then_some(acquisition.resistance_dynamic),
                );
                // Attribute the sampled profile when carriage acquisition completes.
                if !retained_persistence_observation && acquisition.from_local_persistence {
                    local_persistence_incorporations_carriage += 1;
                    self.daily_summary
                        .add_scalar(DailyScalar::LocalPersistenceIncorporationsCarriage, 1);
                }
            }
        }
        let pair_commit_elapsed =
            pair_commit_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());
        pending.clear();
        self.pending_microbiome_acquisitions = pending;
        self.microbiome_acquisition_events = microbiome_events;
        self.microbiome_acquisition_masks = microbiome_masks;

        // Official v1 completes this bacterium's carriage acquisition,
        // same-day clearance, and carriage progression before committing the
        // already-drawn infection acquisition.  Infection risk above was
        // deliberately generated from the pre-rule carriage snapshot; only
        // the later transition observes the post-carriage state.  Keeping
        // progression after infection commit reverses S53/S54 transitions and
        // also lets incoming infection inheritance read stale carriage.
        let (
            microbiome_progress_clearances,
            microbiome_progress_mechanism_evaluations,
            microbiome_progress_checksum,
            microbiome_clearance_due_entries,
            microbiome_clearance_absent_entries,
            microbiome_clearance_superseded_entries,
            microbiome_progression_elapsed,
        ) = if let Some(clearance_prefetch_distance) = clearance_prefetch_distance {
            let microbiome_progression_start = Instant::now();
            let (
                clearances,
                mechanism_evaluations,
                checksum,
                due_entries,
                absent_entries,
                superseded_entries,
            ) = self.progress_microbiomes(timestep, seed, clearance_prefetch_distance);
            if self.deferred_carrier_reconciliation {
                self.reconcile_infection_carriage();
            }
            (
                clearances,
                mechanism_evaluations,
                checksum,
                due_entries,
                absent_entries,
                superseded_entries,
                microbiome_progression_start.elapsed(),
            )
        } else {
            (0, 0, 0, 0, 0, 0, Duration::ZERO)
        };

        let infection_application_start = self.acquisition_stage_timing.then(Instant::now);
        let mut infection_prevented_events = 0u64;
        let mut local_persistence_incorporations_infection = 0u64;
        let mut local_persistence_sample_hits_infection = 0u64;
        for &event in &infection_events {
            let bacteria_idx = event.bacteria as usize;
            let person = event.person as usize;
            // Current-upstream episode ownership: any positive record owns the
            // pair and blocks reacquisition, irrespective of the separate
            // clinical-activity threshold. The generator applies the same
            // predicate; this writer recheck protects forced/alternate routes.
            // Exact age in days splits the 5-17 band without changing other organisms.
            let sti_kind = sti::kind(bacteria_idx);
            if sti_kind.is_some()
                && age_at_delta(
                    self.age_days_at_anchor_by_person[person],
                    self.age_delta_at(timestep),
                ) < sti::MIN_AGE
            {
                continue;
            }
            match self.classify_acquisition_pair(bacteria_idx, person) {
                AcquisitionPairClassification::Active
                | AcquisitionPairClassification::Lingering { .. } => {
                    if let Some(expected_hazard) = infection_report
                        .expected_hazard
                        .as_mut()
                        .filter(|report| report.bacteria == bacteria_idx)
                    {
                        expected_hazard.active_rejections += 1;
                    }
                    continue;
                }
                AcquisitionPairClassification::Fresh => {}
            }
            let context = if prepared_acquisition_context {
                event.context()
            } else {
                self.acquisition_population.context(person)
            };
            debug_assert_eq!(event.context(), self.acquisition_population.context(person));
            // Follow `13e99a3` ordering. Form and sanitize the incoming genotype once,
            // then evaluate that mask at the prevention gate. Count incorporation only on
            // acceptance, regardless of whether persistence supplied the profile.
            let (any_mask, majority_mask, sampled_from_local_persistence) =
                self.sample_infection_acquisition_masks(event, context, timestep);
            // Count a persistence hit at sampling, before prevention determines whether
            // the profile is incorporated.
            if sampled_from_local_persistence {
                local_persistence_sample_hits_infection += 1;
            }
            let gate_cell = if infection_report
                .expected_hazard
                .as_ref()
                .is_some_and(|report| report.bacteria == bacteria_idx)
            {
                Some(prevention_gate_cell_index(
                    event.preexisting_carrier(),
                    timestep >= PREVENTION_GATE_CUT_STEP,
                    event.context().in_hospital,
                ))
            } else {
                None
            };
            let mut gate_record = gate_cell.map(|cell_index| (cell_index, false));
            if let (Some((cell_index, was_final_qualifying)), Some(gate)) = (
                gate_record.as_mut(),
                infection_report
                    .expected_hazard
                    .as_mut()
                    .and_then(|report| report.prevention_gate.as_deref_mut()),
            ) {
                let efficacy = self.program.antibiotic_infection_prevention_efficacy();
                *was_final_qualifying = self.observe_prevention_gate_input(
                    &event,
                    any_mask,
                    efficacy,
                    &mut gate.cells[*cell_index],
                );
                if event.treated() {
                    gate.record_treated_witness(*cell_index);
                }
            }
            if self.current_antibiotics_prevent_infection(event, timestep, any_mask) {
                infection_prevented_events += 1;
                if let Some(expected_hazard) = infection_report
                    .expected_hazard
                    .as_mut()
                    .filter(|report| report.bacteria == bacteria_idx)
                {
                    expected_hazard.prevented_events += 1;
                    if let Some((cell_index, _)) = gate_record {
                        if let Some(gate) = expected_hazard.prevention_gate.as_deref_mut() {
                            gate.record_prevented(cell_index);
                        }
                    }
                }
                self.daily_summary
                    .add_scalar(DailyScalar::InfectionsPrevented, 1);
                self.daily_summary.add_bacteria(
                    DailyBacteriaCount::InfectionsPrevented,
                    bacteria_idx,
                    1,
                );
                continue;
            }
            let age_days = age_at_delta(
                self.age_days_at_anchor_by_person[person],
                self.age_delta_at(timestep),
            );
            let age_growth_idx = infection_growth_age_bucket(age_days);
            let immunodeficient = self.immunodeficient_by_person[person] != 0;
            let syndrome_idx = self.syndrome_program.sample(
                bacteria_idx,
                age_days,
                splitmix64(event.stream ^ 0xCA5A_8263_9512_1157),
            ) as usize;
            let host_growth_multiplier = self.program.bacteria_growth_age_multiplier()
                [age_growth_idx]
                * if immunodeficient {
                    self.program.bacteria_growth_immunodeficiency_multiplier()
                } else {
                    1.0
                };
            let initial_level = self.program.bacteria_initial_level()[bacteria_idx];
            let initial_active = initial_level > INFECTION_EPS;
            let profile = self.infection_genotypes.register_new_infection_mask(
                &self.program,
                bacteria_idx,
                any_mask,
                initial_active,
                InfectionProfileContext {
                    hospital_acquired: context.in_hospital,
                    hospitalized: context.in_hospital,
                },
            );
            let has_any_resistance = self
                .infection_genotypes
                .profile_has_any_positive(bacteria_idx, profile);
            let stored_resistance_positive = self
                .infection_genotypes
                .profile_has_any_stored_positive(bacteria_idx, profile);
            let carrier = self.microbiomes.contains(person, bacteria_idx);
            let hgt_old_mask = if self.hgt_donor_index.is_some() && carrier {
                self.microbiomes.mask(person, bacteria_idx)
            } else {
                0
            };
            let baseline_change = self.program.bacteria_base_growth()[bacteria_idx]
                * host_growth_multiplier
                * self.program.syndrome_growth_multiplier()[syndrome_idx];
            let clearance_base_log_odds = self.program.clearance_base_log_odds()
                + self.program.clearance_bacteria_log_odds_adjustment()[bacteria_idx]
                + self.program.clearance_age_log_odds_by_age_bucket()[context.age_bucket as usize]
                + if immunodeficient {
                    self.program.clearance_immunodeficient_log_odds_adjustment()
                } else {
                    0.0
                };
            let infection_record = self.infections[bacteria_idx].push(
                event.person,
                splitmix64(event.stream ^ 0x8EBC_6AF0_9C88_C6E3),
                any_mask,
                majority_mask,
                profile,
                syndrome_idx as u8,
                initial_level,
                baseline_change,
                self.program.drug_activity_to_bacteria_level_multiplier(),
                next_resistance_activity_day(timestep),
                clearance_base_log_odds,
                0,
                context.in_hospital,
                has_any_resistance,
                carrier,
            );
            if sti::in_window(timestep) {
                if self.daily_summary.enabled() {
                    self.infections[bacteria_idx].course[infection_record]
                        .observed
                        .entry = if context.in_hospital {
                        pathways::Entry::Hospital
                    } else {
                        pathways::Entry::Community
                    };
                }
                self.bloodstream_summary.acquire(
                    bacteria_idx,
                    syndrome_idx as u8,
                    &mut self.infections[bacteria_idx].course[infection_record],
                );
                self.joints.acquire(
                    (
                        person,
                        bacteria_idx,
                        self.infections[bacteria_idx].stream[infection_record],
                    ),
                    syndrome_idx as u8,
                );
            }
            if let Some(k) = sti_kind {
                let inf = &mut self.infections[bacteria_idx];
                let stream = inf.stream[infection_record];
                let episode = &mut inf.course[infection_record];
                episode.early_immune_control_propensity = false;
                // Silent established infection has a low, stable positive level.
                episode.immune_controlled =
                    !sti::may_present(k, self.male_by_person[person] != 0, stream);
                if sti::in_window(timestep) {
                    let out = &mut self.sti_summary.0[k];
                    out[0] += 1;
                    out[9] += u64::from(age_days < 15 * 365);
                    out[10] += u64::from(age_days >= 65 * 365);
                    out[11] += u64::from((15 * 365..50 * 365).contains(&age_days));
                }
            }
            // The prevention gate has accepted the sampled genotype. Count incorporation
            // at this push so prevented events contribute no completed acquisition.
            if let Some(observer) = &mut self.journeys {
                observer.acquire(
                    timestep as u32,
                    self.global_start + person,
                    bacteria_idx,
                    &self.infections[bacteria_idx],
                    infection_record,
                    age_days,
                    self.male_by_person[person] != 0,
                    self.region_living_by_person[person],
                    self.clinical_program.onset_threshold(bacteria_idx),
                    self.care_program.severe_symptom_level_threshold(),
                );
            }
            if sampled_from_local_persistence {
                local_persistence_incorporations_infection += 1;
                self.daily_summary
                    .add_scalar(DailyScalar::LocalPersistenceIncorporationsInfection, 1);
            }
            if initial_active {
                self.infection_mechanism_tracker
                    .activate(bacteria_idx, any_mask);
            }
            let person_link = self
                .person_infections
                .insert(person, bacteria_idx, infection_record);
            self.infections[bacteria_idx].person_link[infection_record] = person_link;
            if let Some(expected_hazard) = infection_report
                .expected_hazard
                .as_mut()
                .filter(|report| report.bacteria == bacteria_idx)
            {
                expected_hazard.accepted_events += 1;
                if let Some((cell_index, was_final_qualifying)) = gate_record {
                    if let Some(gate) = expected_hazard.prevention_gate.as_deref_mut() {
                        gate.record_accepted(cell_index);
                        if was_final_qualifying {
                            gate.record_final_qualifying_accepted(cell_index);
                        }
                    }
                }
            }
            if let Some(index) = self.hgt_donor_index.as_mut() {
                index.transition_infection(person, bacteria_idx, 0, any_mask, hgt_old_mask);
            }
            self.post_infection_evaluations
                .schedule(person, bacteria_idx, timestep);
            self.acquisition_population
                .set_infected(bacteria_idx, person, true);
            // S24 in `13e99a3` counts the new record only above `INFECTION_EPS`. At
            // insertion, `context.in_hospital` gives the current care location.
            let context_class = InfectionContextClassification {
                above_eps: initial_active,
                carrier,
                hospitalized: context.in_hospital,
                resistant: has_any_resistance,
            };
            adjust_infection_context_stocks(
                &self.daily_summary_exchange,
                self.worker_id,
                bacteria_idx,
                context_class,
                true,
            );
            self.active_infections_by_person[person] =
                self.active_infections_by_person[person].saturating_add(1);
            // Add above-epsilon acquisitions to S60/S69/B13 using the current treatment
            // mask.
            if initial_active {
                self.current_state_infection_activated(
                    person,
                    bacteria_idx,
                    syndrome_idx,
                    stored_resistance_positive,
                );
            }
            // Count above-epsilon records across all bacteria.
            if context_class.above_eps {
                self.active_above_eps_infections_by_person[person] =
                    self.active_above_eps_infections_by_person[person].saturating_add(1);
            }
            // The v1 `total_currently_infected` count covers people with active clinical
            // infections above the threshold. Slab occupancy also includes lingering
            // records.
            if context_class.above_eps
                && self
                    .program
                    .included_in_clinical_population_summary(bacteria_idx)
            {
                if self.active_clinical_infections_by_person[person] == 0 {
                    self.clinically_infected_people += 1;
                }
                self.active_clinical_infections_by_person[person] =
                    self.active_clinical_infections_by_person[person].saturating_add(1);
            }
            #[cfg(feature = "v3-b17-mode-observer")]
            if self.b17_mode_observer.enabled() {
                let raw_marker_resistance = self
                    .testing_program
                    .serious_marker_drug_index(bacteria_idx)
                    .map(|drug| self.infection_genotypes.profile(bacteria_idx, profile)[drug]);
                if let Some(serious) =
                    classify_b17_marker_eligible_acquisition(raw_marker_resistance)
                {
                    self.b17_mode_observer
                        .observe_accepted_marker_eligible_acquisition(person, serious);
                }
            }
            if self.daily_summary.enabled() {
                self.case_fatality
                    .observe(timestep, event.person, bacteria_idx, || {
                        self.infection_genotypes.profile(bacteria_idx, profile)
                    });
                let serious_marker = self.testing_program.serious_marker_drug_index(bacteria_idx);
                let has_serious_resistance = serious_marker.is_some_and(|drug| {
                    current_v1_bounded_resistance(
                        self.infection_genotypes.profile(bacteria_idx, profile)[drug],
                    ) > INFECTION_EPS
                });
                let global_person = self.acquisition_population.global_person(person);
                let living_region = self.region_living_by_person[person];
                let home_region =
                    resolved_v1_output_region(Region::Home as u8, living_region, global_person)
                        as usize;
                let acquisition_region =
                    resolved_v1_output_region(context.region, living_region, global_person)
                        as usize;
                self.daily_summary
                    .record_acquisition_context(DailyAcquisitionEvent {
                        person,
                        bacteria: bacteria_idx,
                        syndrome: syndrome_idx,
                        preexisting_carrier: event.preexisting_carrier(),
                        carrier_at_acquisition: carrier,
                        home_region,
                        acquisition_region,
                        age_days,
                        hospital_acquired: context.in_hospital,
                        has_any_resistance: stored_resistance_positive,
                        serious_marker_eligible: serious_marker.is_some(),
                        has_serious_resistance,
                    });
            }
            // A new record starts asymptomatic. The active syndrome projection includes
            // it only after onset sets the symptom flag.
            self.mark_treatment_context_dirty(person);
            self.mark_care_dirty(person);
        }
        let infection_application_elapsed =
            infection_application_start.map_or(Duration::ZERO, |stage_start| stage_start.elapsed());
        self.infection_acquisition_events = infection_events;
        AcquisitionApplyReport {
            microbiome: microbiome_report,
            infection: infection_report,
            microbiome_treated_events,
            treated_baseline_clearances,
            infection_prevented: infection_prevented_events,
            same_day_microbiome_clearances,
            same_day_treated_microbiome_clearances,
            microbiome_progress_clearances,
            microbiome_progress_mechanism_evaluations,
            microbiome_progress_checksum,
            microbiome_clearance_due_entries,
            microbiome_clearance_absent_entries,
            microbiome_clearance_superseded_entries,
            local_persistence_incorporations_infection,
            local_persistence_incorporations_carriage,
            local_persistence_sample_hits_infection,
            local_persistence_sample_hits_carriage,
            native_full_evaluations,
            #[cfg(test)]
            scalar_postprocess_applies: u64::from(
                native_baseline_clearance
                    .as_ref()
                    .is_some_and(|report| report.applied && !report.fully_evaluated),
            ),
            infection_generation_elapsed,
            microbiome_generation_elapsed,
            microbiome_evaluation_elapsed,
            genotype_activation_elapsed,
            pair_commit_elapsed,
            infection_application_elapsed,
            microbiome_progression_elapsed,
            checksum,
        }
    }

    #[inline(never)]
    fn reconcile_infection_carriage(&mut self) {
        for (bacteria_idx, infections) in self.infections.iter_mut().enumerate() {
            if self.native_carrier_reconciliation
                && infections.len() >= self.native_carrier_min_records
            {
                let [carrier_delta, resistant_carrier_delta] = native_reconcile_infection_carriage(
                    &infections.person,
                    &mut infections.clinical_flags,
                    &infections.level,
                    self.microbiomes.bacteria_masks(),
                    1u64 << bacteria_idx,
                );
                self.daily_summary_exchange.adjust_infection_context_stock(
                    self.worker_id,
                    DailyInfectionContextStock::CarrierInfections,
                    bacteria_idx,
                    carrier_delta,
                );
                self.daily_summary_exchange.adjust_infection_context_stock(
                    self.worker_id,
                    DailyInfectionContextStock::ResistantCarrierInfections,
                    bacteria_idx,
                    resistant_carrier_delta,
                );
                continue;
            }

            for record in 0..infections.len() {
                let person = infections.person[record] as usize;
                let carrier = self.microbiomes.contains(person, bacteria_idx);
                reconcile_infection_carriage_record(
                    &self.daily_summary_exchange,
                    infections,
                    self.worker_id,
                    bacteria_idx,
                    record,
                    carrier,
                );
            }
        }
    }

    #[inline]
    fn commit_microbiome_acquisition(
        &mut self,
        person: usize,
        bacteria_idx: usize,
        mask: u64,
        profile: GenotypeProfileId,
        acquired_day: u32,
        clearance_due: u32,
        timestep: u64,
        seed: u64,
        poll_carrier_on_commit: bool,
        fused_new_pair_resistance: bool,
        prepared_resistance_dynamic: Option<bool>,
    ) {
        self.microbiomes.insert(
            person,
            bacteria_idx,
            mask,
            profile,
            acquired_day,
            clearance_due,
        );
        let prepared_hgt_transition = self
            .hgt_donor_index
            .as_ref()
            .and_then(|index| index.prepare_microbiome_transition(person, bacteria_idx, 0, mask));
        let infection_present = if prepared_hgt_transition.is_some() || poll_carrier_on_commit {
            self.acquisition_population
                .is_infected(bacteria_idx, person)
        } else {
            false
        };
        if let Some(prepared) = prepared_hgt_transition {
            self.hgt_donor_index
                .as_mut()
                .expect("v3 prepared HGT transition lost its donor index")
                .apply_prepared_microbiome_transition(prepared, infection_present);
        }
        if poll_carrier_on_commit && infection_present {
            let reference = self
                .person_infections
                .find_bacteria(person, bacteria_idx)
                .expect("v3 infected acquisition state must have an infection record");
            let record = reference.record as usize;
            // Update the carrier flag for every record. Only levels strictly above
            // `INFECTION_EPS` count under `13e99a3`.
            let above_eps = self.infections[bacteria_idx].level[record] > INFECTION_EPS;
            let flags = &mut self.infections[bacteria_idx].clinical_flags[record];
            debug_assert_eq!(*flags & INFECTION_CARRIER, 0);
            *flags |= INFECTION_CARRIER;
            if above_eps {
                self.daily_summary_exchange
                    .increment_infection_context_stock(
                        self.worker_id,
                        DailyInfectionContextStock::CarrierInfections,
                        bacteria_idx,
                    );
                if *flags & INFECTION_ANY_RESISTANCE != 0 {
                    self.daily_summary_exchange
                        .increment_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::ResistantCarrierInfections,
                            bacteria_idx,
                        );
                }
            }
        }
        let pair = microbiome_pair(person, bacteria_idx, self.program.bacteria_count());
        if self.microbiome_clearance {
            self.schedule_microbiome_clearance(person, bacteria_idx, clearance_due, timestep);
        }
        self.acquisition_population
            .set_microbiome(bacteria_idx, person, true);
        if fused_new_pair_resistance {
            self.initialize_new_microbiome_resistance(
                person,
                bacteria_idx,
                mask,
                timestep,
                seed,
                prepared_resistance_dynamic,
            );
        } else {
            self.microbiome_new_pairs.push(pair);
        }
    }

    /// Look-ahead for one upcoming `commit_new_microbiome_pair_resolved`, beyond
    /// the insert hints every route issues: the record's second line when it
    /// straddles one, the episode word the writer rechecks, the presence and
    /// blocked words the commit updates, and the treatment generation that
    /// stamps the new pair's context. Each is a random access into shard-sized
    /// state that the commit would otherwise wait for one event at a time.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    fn prefetch_new_microbiome_pair_resolved(&self, person: usize, bacteria_idx: usize) {
        self.microbiomes
            .prefetch_insert_pair_tail(person, bacteria_idx);
        self.acquisition_population
            .prefetch_microbiome_commit(bacteria_idx, person);
        self.treatments.prefetch_active_generation(person);
    }

    /// One brand-new carriage pair committed as a single resolved transaction.
    ///
    /// For every shard state this performs exactly the transitions of
    /// `commit_microbiome_acquisition` with `poll_carrier_on_commit == false`
    /// and `fused_new_pair_resistance == true`, including its
    /// `initialize_new_microbiome_resistance`, in the same order and with the
    /// same checks, draws and wheel insertions. It omits only work that
    /// repeated what the transaction already holds:
    ///
    /// - the insertion resolves the pair's record once and the schedule fields
    ///   are finished through that slot, not by resolving person × bacterium
    ///   again for each field;
    /// - the clearance due day the insertion stored is not stored a second time;
    /// - the wheel pair id is derived once for both wheels;
    /// - the presence read, presence write and blocked write share one resolved
    ///   word and bit;
    /// - a host-eligible mask leaves nothing for the stored-record repair to do,
    ///   so the record just written is not read back. Any other mask takes the
    ///   addressed initializer, which repairs it exactly as before.
    ///
    /// The carrier-flag poll and the queued new-pair route are the branches this
    /// transaction does not carry; a commit that needs either keeps the
    /// addressed commit.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn commit_new_microbiome_pair_resolved(
        &mut self,
        person: usize,
        bacteria_idx: usize,
        mask: u64,
        profile: GenotypeProfileId,
        acquired_day: u32,
        clearance_due: u32,
        timestep: u64,
        seed: u64,
        prepared_resistance_dynamic: Option<bool>,
    ) {
        let slot = self.microbiomes.insert_resolved(
            person,
            bacteria_idx,
            mask,
            profile,
            acquired_day,
            clearance_due,
        );
        if let Some(index) = self.hgt_donor_index.as_mut() {
            if let Some(prepared) =
                index.prepare_microbiome_transition(person, bacteria_idx, 0, mask)
            {
                let infection_present = self
                    .acquisition_population
                    .is_infected(bacteria_idx, person);
                index.apply_prepared_microbiome_transition(prepared, infection_present);
            }
        }
        let pair = microbiome_pair(person, bacteria_idx, self.program.bacteria_count());
        if self.microbiome_clearance {
            // `insert_resolved` stored this due day in the record already.
            self.microbiome_clearance_wheel
                .schedule(pair, clearance_due, timestep);
        }
        self.acquisition_population
            .set_microbiome_acquired(bacteria_idx, person);
        if mask & !self.program.host_eligible_mechanism_mask(bacteria_idx) != 0 {
            self.initialize_host_ineligible_new_microbiome_resistance(
                person,
                bacteria_idx,
                mask,
                timestep,
                seed,
                prepared_resistance_dynamic,
            );
            return;
        }
        let dynamic = prepared_resistance_dynamic.unwrap_or_else(|| {
            self.treatments.active_mask(person) != 0 || self.care_population.is_hospitalized(person)
        });
        if dynamic {
            self.microbiomes
                .set_resolved_resistance_context(slot, MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED);
            return;
        }
        let event_seed = microbiome_resistance_event_seed(
            seed,
            timestep,
            self.global_start + person,
            bacteria_idx,
        );
        let due = self
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                bacteria_idx,
                mask,
                0,
                false,
                timestep,
                event_seed,
            );
        self.microbiomes.set_resolved_resistance_schedule(
            slot,
            due,
            microbiome_resistance_context(self.treatments.active_generation(person), false),
        );
        self.microbiome_resistance_wheel
            .schedule(pair, due, timestep);
    }

    /// The addressed initializer for a new pair whose mask carries
    /// host-ineligible bits, kept out of the resolved transaction's straight
    /// line: its stored-record repair rewrites the record, the genotype count
    /// and the HGT union before any schedule is computed.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    #[cold]
    #[inline(never)]
    fn initialize_host_ineligible_new_microbiome_resistance(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        timestep: u64,
        seed: u64,
        prepared_dynamic: Option<bool>,
    ) {
        self.initialize_new_microbiome_resistance(
            person,
            bacteria,
            mask,
            timestep,
            seed,
            prepared_dynamic,
        );
    }

    #[inline]
    fn initialize_new_microbiome_resistance(
        &mut self,
        person: usize,
        bacteria: usize,
        mask: u64,
        timestep: u64,
        seed: u64,
        prepared_dynamic: Option<bool>,
    ) {
        // In the fused initializer, repair the new record and sanitize the caller's mask
        // before computing the due day.
        repair_microbiome_stored_record(
            &self.program,
            &mut self.microbiomes,
            &mut self.microbiome_genotypes,
            &mut self.hgt_donor_index,
            &self.acquisition_population,
            person,
            bacteria,
            #[cfg(feature = "v3-versioned-pair-events")]
            MicrobiomeRepairSchedule::CallerInstallsImmediate,
            #[cfg(feature = "v3-versioned-pair-events")]
            &mut self.microbiome_resistance_wheel,
            #[cfg(feature = "v3-versioned-pair-events")]
            &mut self.microbiome_resistance_dirty_pairs,
        );
        let mask = mask & self.program.host_eligible_mechanism_mask(bacteria);
        let dynamic = prepared_dynamic.unwrap_or_else(|| {
            self.treatments.active_mask(person) != 0 || self.care_population.is_hospitalized(person)
        });
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        if dynamic {
            self.microbiomes.set_resistance_context(
                person,
                bacteria,
                MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
            );
            return;
        }

        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let active_drugs = 0;
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let hospitalized = false;
        #[cfg(feature = "v3-versioned-pair-events")]
        let (active_drugs, hospitalized) = if dynamic {
            (
                self.treatments.active_mask(person),
                self.care_population.is_hospitalized(person),
            )
        } else {
            (0, false)
        };
        let event_seed =
            microbiome_resistance_event_seed(seed, timestep, self.global_start + person, bacteria);
        #[cfg(feature = "v3-versioned-pair-events")]
        let event_seed = if dynamic {
            event_seed ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM
        } else {
            event_seed
        };
        let due = self
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                bacteria,
                mask,
                active_drugs,
                hospitalized,
                timestep,
                event_seed,
            );
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        self.microbiomes.set_resistance_context(
            person,
            bacteria,
            microbiome_resistance_context(self.treatments.active_generation(person), false),
        );
        self.schedule_microbiome_resistance(person, bacteria, due, timestep);
    }

    fn sample_microbiome_acquisition_mask(
        &self,
        event: AcquisitionEvent,
        context: AcquisitionPersonContext,
    ) -> (u64, bool) {
        let bacteria_idx = event.bacteria as usize;
        let probability = self
            .acquisition_program
            .microbiome_profile_inheritance_probability(bacteria_idx, context.in_hospital, 1.0);
        let gate = splitmix64(event.stream ^ 0xA409_3822_299F_31D0);
        if unit_f64(gate) >= probability {
            return (0, false);
        }
        let sample_draw = splitmix64(event.stream ^ 0x082E_FA98_EC4E_6C89);
        // Carriage sampling is uniform within the context stratum, including the
        // unweighted hospital stratum. Try that stratum's local persistence archive
        // before its active pool.
        let sampled = self.profile_exchange.sample_profile_typed(
            context.region as usize,
            bacteria_idx,
            context.in_hospital,
            sample_draw,
        );
        sampled
            .map(|sample| {
                (
                    sanitize_acquired_profile(
                        &self.program,
                        &self.acquisition_program,
                        bacteria_idx,
                        sample.mask,
                    ),
                    sample.from_local_persistence,
                )
            })
            .unwrap_or((0, false))
    }

    fn sample_infection_acquisition_masks(
        &self,
        event: AcquisitionEvent,
        context: AcquisitionPersonContext,
        timestep: u64,
    ) -> (u64, u64, bool) {
        let bacteria_idx = event.bacteria as usize;
        let human_probability = self
            .acquisition_program
            .infection_human_reservoir_probability(bacteria_idx, context.in_hospital);
        let from_human =
            unit_f64(splitmix64(event.stream ^ 0x4528_21E6_38D0_1377)) < human_probability;
        let mut majority_mask: u64;
        let mut sampled_from_local_persistence = false;
        if from_human {
            // Tip: hospital-acquired infections can only prune a configured fraction
            // of mechanism-free candidates; there is no concentration weighting.
            let prune = self
                .acquisition_program
                .hospital_resistance_prune_susceptible_percent()[bacteria_idx];
            let sample_draw = splitmix64(event.stream ^ 0xBE54_66CF_34E9_0C6C);
            // Both samplers try the local persistence archive before the active pool.
            // Attribute a profile to persistence under `13e99a3` only when
            // `from_local_persistence && eligible_profile != 0`.
            let sampled = if context.in_hospital && prune > 0.0 {
                self.profile_exchange
                    .sample_profile_hospital_enriched_typed(
                        context.region as usize,
                        bacteria_idx,
                        sample_draw,
                    )
            } else {
                self.profile_exchange.sample_profile_typed(
                    context.region as usize,
                    bacteria_idx,
                    context.in_hospital,
                    sample_draw,
                )
            };
            majority_mask = sampled
                .map(|sample| {
                    let eligible_profile = sanitize_acquired_profile(
                        &self.program,
                        &self.acquisition_program,
                        bacteria_idx,
                        sample.mask,
                    );
                    sampled_from_local_persistence =
                        sample.from_local_persistence && eligible_profile != 0;
                    eligible_profile
                })
                .unwrap_or(0);
        } else {
            majority_mask =
                self.sample_non_human_resistance(event, context.region as usize, timestep);
        }

        let mut any_mask = majority_mask;
        if self.acquisition_program.is_tb(bacteria_idx)
            && simulation_year(timestep) >= 1966.0
            && self
                .acquisition_program
                .tb_guaranteed_rifampicin_resistance()
                > 0.0
        {
            if let Some(rifampicin_idx) = self.acquisition_program.rifampicin_drug_idx() {
                for mechanism_idx in 0..self.program.mechanism_count() {
                    let bit = 1u64 << mechanism_idx;
                    if self.acquisition_program.known_mechanism_mask() & bit != 0
                        && self.program.mechanism_applies(
                            mechanism_idx,
                            bacteria_idx,
                            rifampicin_idx,
                        )
                    {
                        any_mask |= bit;
                        majority_mask |= bit;
                    }
                }
            }
        }
        if unit_f64(splitmix64(event.stream ^ 0xC0AC_29B7_C97C_50DD))
            < self.acquisition_program.carrier_inheritance_probability()
        {
            let mut candidates = self.microbiome_mask_for_person(bacteria_idx, event.person)
                & !any_mask
                & sanitize_acquired_profile(
                    &self.program,
                    &self.acquisition_program,
                    bacteria_idx,
                    u64::MAX,
                );
            while candidates != 0 {
                let mechanism_idx = candidates.trailing_zeros() as usize;
                let bit = 1u64 << mechanism_idx;
                candidates &= !bit;
                let draw = splitmix64(
                    event.stream
                        ^ (mechanism_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ 0x3F84_D5B5_B547_0917,
                );
                if unit_f64(draw)
                    < self
                        .acquisition_program
                        .infection_from_microbiome_dampening()
                {
                    any_mask |= bit;
                }
            }
        }
        (any_mask, majority_mask, sampled_from_local_persistence)
    }

    fn sample_non_human_resistance(
        &self,
        event: AcquisitionEvent,
        region_idx: usize,
        timestep: u64,
    ) -> u64 {
        let bacteria_idx = event.bacteria as usize;
        let year = simulation_year(timestep);
        let host_mask = self.program.host_eligible_mechanism_mask(bacteria_idx);
        let mut mask = 0u64;
        for mechanism_idx in 0..self.program.mechanism_count() {
            let bit = 1u64 << mechanism_idx;
            if self.acquisition_program.known_mechanism_mask() & bit == 0 || host_mask & bit == 0 {
                continue;
            }
            let static_floor = self.acquisition_program.environmental_mechanism_floor(
                bacteria_idx,
                mechanism_idx,
                year,
            );
            // Under `64d921a`, exogenous acquisition reads only the current region's
            // ratchet peak.
            // SAFETY: Acquisition runs in the read epoch after the sole writer publishes.
            // At the ordinary barrier, all readers wait for the global last worker's
            // closure to return. In the pipeline, the `commit_claimed` CAS winner writes
            // after all merge pairs complete, and readers wait for
            // `committed_generation`. No checkpoint restore is in flight.
            let ratchet_floor = self
                .acquisition_program
                .ratchet_floor(mechanism_idx, unsafe {
                    self.profile_exchange.peak_mechanism_prevalence(
                        region_idx,
                        bacteria_idx,
                        mechanism_idx,
                    )
                });
            let probability = static_floor.max(ratchet_floor).clamp(0.0, 1.0);
            let draw = splitmix64(
                event.stream
                    ^ (mechanism_idx as u64).wrapping_mul(0xA24B_AED4_963E_E407)
                    ^ 0x9FB2_1C65_1E98_DF25,
            );
            if unit_f64(draw) < probability {
                mask |= bit;
            }
        }

        mask
    }

    fn microbiome_mask_for_person(&self, bacteria_idx: usize, person: u32) -> u64 {
        let person = person as usize;
        self.microbiomes
            .contains(person, bacteria_idx)
            .then(|| self.microbiomes.mask(person, bacteria_idx))
            .unwrap_or(0)
    }

    /// Pure observation of the prevention-gate inputs for one target event.
    /// Mirrors `current_antibiotics_prevent_infection` exactly —
    /// current-course guard, level, pair potency, incoming-mask resistance,
    /// and the strict 0.5 threshold — but evaluates no efficacy draw, so it
    /// can never change the gate's outcome, consume RNG, or mutate state.
    /// Returns whether the event had at least one final-qualifying current
    /// drug, retained by the caller for the outcome cross-partition.
    fn observe_prevention_gate_input(
        &self,
        event: &AcquisitionEvent,
        incoming_any_mask: u64,
        efficacy: f64,
        cell: &mut PreventionGateCell,
    ) -> bool {
        let person = event.person as usize;
        let bacteria_idx = event.bacteria as usize;
        let mut current_lanes = [0usize; PREVENTION_GATE_MAX_CURRENT_DRUGS];
        let mut base_lanes = [0usize; PREVENTION_GATE_MAX_CURRENT_DRUGS];
        let mut blocked_lanes = [0usize; PREVENTION_GATE_MAX_CURRENT_DRUGS];
        let mut final_lanes = [0usize; PREVENTION_GATE_MAX_CURRENT_DRUGS];
        let mut current_count = 0usize;
        let mut base_count = 0usize;
        let mut blocked_count = 0usize;
        let mut final_count = 0usize;
        for exposure in self.treatments.activity_exposures_for_person(person) {
            if !self.treatments.reaches_infection(
                person,
                event.bacteria as usize,
                exposure.drug as usize,
            ) {
                continue;
            }
            if exposure.level <= 0.0 {
                continue;
            }
            if !self
                .treatments
                .has_current_drug(person, exposure.drug as usize)
            {
                continue;
            }
            let drug_idx = exposure.drug as usize;
            current_lanes[current_count] = drug_idx;
            current_count += 1;
            let potency =
                self.program.pair_potency()[self.program.pair_index(bacteria_idx, drug_idx)];
            // Base qualification precedes incoming resistance.
            if infection_prevention_activity_qualifies(potency, exposure.level, 0.0) {
                base_lanes[base_count] = drug_idx;
                base_count += 1;
                let normalized_resistance = self.program.canonical_microbiome_resistance(
                    bacteria_idx,
                    drug_idx,
                    incoming_any_mask,
                );
                if infection_prevention_activity_qualifies(
                    potency,
                    exposure.level,
                    normalized_resistance,
                ) {
                    final_lanes[final_count] = drug_idx;
                    final_count += 1;
                } else {
                    blocked_lanes[blocked_count] = drug_idx;
                    blocked_count += 1;
                }
            }
        }
        cell.record_classified_lanes(
            &current_lanes[..current_count],
            &base_lanes[..base_count],
            &blocked_lanes[..blocked_count],
            &final_lanes[..final_count],
            efficacy,
        );
        final_count > 0
    }

    /// ACQ-14 per-current-drug prevention law. The gate evaluates the INCOMING
    /// complete genotype — including a local-persistence genotype when one
    /// was selected — never the person's pre-existing microbiome mask. It
    /// runs after the incoming mask is formed, before incorporation.
    fn current_antibiotics_prevent_infection(
        &self,
        event: AcquisitionEvent,
        timestep: u64,
        incoming_any_mask: u64,
    ) -> bool {
        let person = event.person as usize;
        let bacteria_idx = event.bacteria as usize;
        for exposure in self.treatments.activity_exposures_for_person(person) {
            if !self.treatments.reaches_infection(
                person,
                event.bacteria as usize,
                exposure.drug as usize,
            ) {
                continue;
            }
            if exposure.level <= 0.0 {
                continue;
            }
            // OSE-011 repair: the prevention gate evaluates CURRENT courses
            // only, exactly as official v1's load-bearing `cur_use_drug`
            // guard (official `ed0243b4` rules/mod.rs:339-341, cleared by
            // `stop_drug_course` before the same-day gate). The activity
            // snapshot intentionally retains stopped-course residual levels
            // for applied-activity/emergence uses; those residual records are
            // not current therapy and must not prevent acquisition.
            if !self
                .treatments
                .has_current_drug(person, exposure.drug as usize)
            {
                continue;
            }
            let drug_idx = exposure.drug as usize;
            let normalized_resistance = self.program.canonical_microbiome_resistance(
                bacteria_idx,
                drug_idx,
                incoming_any_mask,
            );
            if infection_prevention_activity_qualifies(
                self.program.pair_potency()[self.program.pair_index(bacteria_idx, drug_idx)],
                exposure.level,
                normalized_resistance,
            ) {
                if unit_f64(infection_prevention_drug_draw(
                    event.stream,
                    timestep,
                    drug_idx,
                )) < self.program.antibiotic_infection_prevention_efficacy()
                {
                    return true;
                }
            }
        }
        false
    }

    /// Returns `(pairs, mechanism_evaluations, deferred_records, checksum,
    /// mdr_tb_multidrug_bonus_applications)`.
    fn apply_activity(&mut self, timestep: u64, seed: u64) -> (u64, u64, u64, u64, u64) {
        self.activity_sum_by_bacteria.fill(0.0);
        self.max_activity_sum_by_bacteria.fill(0.0);
        self.pure_activity_sum_by_bacteria.fill(0.0);
        self.max_pure_activity_sum_by_bacteria.fill(0.0);
        let mut pairs = 0u64;
        let mut mechanism_evaluations = 0u64;
        let mut deferred_records = 0u64;
        let mut mdr_tb_multidrug_bonus_applications = 0u64;
        let treatments = &self.treatments;
        let resistance_program = &self.resistance_program;
        let treatment_program = &self.treatment_program;
        let program = &self.program;
        let care_population = &self.care_population;
        let microbiomes = &mut self.microbiomes;
        #[cfg(feature = "v3-versioned-pair-events")]
        let microbiome_resistance_dirty_pairs = &mut self.microbiome_resistance_dirty_pairs;
        let infections = &mut self.infections;
        let microbiome_genotypes = &mut self.microbiome_genotypes;
        let infection_genotypes = &mut self.infection_genotypes;
        let infection_mechanism_tracker = &mut self.infection_mechanism_tracker;
        let hgt_donor_index = &mut self.hgt_donor_index;
        let daily_summary_exchange = &self.daily_summary_exchange;
        let current_state_tracker = &mut self.current_state;
        let exposure_scratch = &mut self.resistance_exposure_scratch;
        // Reset the owner's S19/S20 cells with the four f64 planes at the start of this
        // stage. These daily flows count each observable infection once during the
        // traversal below.
        daily_summary_exchange.reset_applied_exposure_counters(self.worker_id);
        for bacteria_idx in 0..self.program.bacteria_count() {
            let infection = &mut infections[bacteria_idx];
            infection.antibiotic_effect.fill(0.0);
            if let Some(masks) = infection.output_effective_drug_mask.as_mut() {
                masks.fill(0);
            }
            for infection_idx in 0..infection.len() {
                let person = infection.person[infection_idx] as usize;
                exposure_scratch.clear();
                exposure_scratch.extend(
                    treatments
                        .activity_exposures_for_person(person)
                        .iter()
                        .filter(|exposure| {
                            exposure.level > 0.0
                                && treatments.reaches_infection(
                                    person,
                                    bacteria_idx,
                                    exposure.drug as usize,
                                )
                        })
                        .map(|exposure| ResistanceExposure {
                            drug: exposure.drug as u8,
                            level: exposure.level,
                        }),
                );
                // Current v1 visits every positive-level exposure in canonical
                // drug order when it applies and records antibiotic activity.
                exposure_scratch.sort_unstable_by_key(|exposure| exposure.drug);

                if !resistance_activity_eligible(
                    timestep,
                    infection.resistance_activity_eligible_day[infection_idx],
                ) {
                    // Current v1 acquires an infection in the `!is_infected`
                    // arm, so resistance projection and the scientific activity
                    // effect remain deferred. Its later applied-observation
                    // event still emits all three denominator fields from the
                    // acquired profile; only the stored activity numerator is
                    // zero.
                    deferred_records += 1;
                    let profile =
                        infection_genotypes.profile(bacteria_idx, infection.profile[infection_idx]);
                    let syndrome_idx = infection.syndrome[infection_idx] as usize;
                    for exposure in exposure_scratch.iter().copied() {
                        let [_, max_activity, retained_potency, max_potency] =
                            current_v1_output_activity_terms(
                                program,
                                bacteria_idx,
                                exposure.drug as usize,
                                syndrome_idx,
                                exposure.level,
                                profile[exposure.drug as usize],
                            );
                        self.max_activity_sum_by_bacteria[bacteria_idx] += max_activity;
                        self.pure_activity_sum_by_bacteria[bacteria_idx] += retained_potency;
                        self.max_pure_activity_sum_by_bacteria[bacteria_idx] += max_potency;
                    }
                    // EQ-01 P3 G2: upstream `775ab76` also runs the
                    // infection-level update on the acquisition day
                    // (`src/rules/mod.rs:6004`, `:6305`), and its MDR-TB
                    // bonus check reads the current levels, potency,
                    // penetration and `any_r`, not the stored activity
                    // (`:6454-6505`). The stored explicit activity of a
                    // same-day record is zero (`clear_infection_episode_state`
                    // at `:1575-1579`), so a qualifying record receives exactly
                    // the era-scaled background term. The bonus enters the
                    // scientific effect only; every output plane above is
                    // unchanged.
                    if let Some(bonus) = resistance_program.mdr_tb_multidrug_bonus(
                        program,
                        treatment_program.initial_levels(),
                        bacteria_idx,
                        syndrome_idx,
                        exposure_scratch,
                        profile,
                        infection.antibiotic_effect[infection_idx],
                        timestep,
                    ) {
                        infection.antibiotic_effect[infection_idx] += bonus;
                        mdr_tb_multidrug_bonus_applications += 1;
                    }
                    // Under `ed0243b4` rules/mod.rs:6021-6030, a same-day acquisition or
                    // reacquisition above the threshold contributes to S19 if residual
                    // drug level is positive. Stored activity is deferred and its
                    // numerator is zero, so it cannot contribute to S20 today. The next
                    // eligible day uses its stored activity normally.
                    if infection.level[infection_idx] > INFECTION_EPS
                        && !exposure_scratch.is_empty()
                    {
                        daily_summary_exchange.increment_current_state_stock(
                            self.worker_id,
                            DailyCurrentStateField::ExposedInfectionDays,
                            bacteria_idx,
                        );
                    }
                    continue;
                }
                let hospitalized = care_population.is_hospitalized(person);
                let carrier = microbiomes.contains(person, bacteria_idx);
                let profile_context = InfectionProfileContext {
                    hospital_acquired: infection.clinical_flags[infection_idx]
                        & INFECTION_HOSPITAL_ACQUIRED
                        != 0,
                    hospitalized,
                };
                let mut infection_profile_changed = false;
                let record_active = infection.level[infection_idx] > INFECTION_EPS;
                // B10 is touched only when this record's immutable shared
                // profile id actually transitions. Capture the old
                // stored-u16 predicate lazily at the first transition, then
                // compare once after all same-stage mutations.
                let mut b10_old_stored_positive = None;

                // Use the actual raw old masks to repair each stored compartment before
                // transfer, scheduling or projection reads them. Repair both
                // independently of the transfer outcome. Valid states require no draws or
                // writes.
                let host_mask = program.host_eligible_mechanism_mask(bacteria_idx);
                let raw_any_mask = infection.any_mask[infection_idx];
                let raw_majority_mask = infection.majority_mask[infection_idx];
                if record_active
                    && (raw_any_mask & host_mask != raw_any_mask
                        || raw_majority_mask & (raw_any_mask & host_mask) != raw_majority_mask)
                {
                    b10_old_stored_positive =
                        Some(infection_genotypes.profile_has_any_stored_positive(
                            bacteria_idx,
                            infection.profile[infection_idx],
                        ));
                }
                if repair_infection_stored_record(
                    program,
                    infection,
                    infection_idx,
                    bacteria_idx,
                    infection_genotypes,
                    infection_mechanism_tracker,
                    hgt_donor_index,
                    microbiomes,
                    care_population,
                ) {
                    infection_profile_changed = true;
                }
                if carrier {
                    repair_microbiome_stored_record(
                        program,
                        microbiomes,
                        microbiome_genotypes,
                        hgt_donor_index,
                        &self.acquisition_population,
                        person,
                        bacteria_idx,
                        #[cfg(feature = "v3-versioned-pair-events")]
                        MicrobiomeRepairSchedule::DirtyDrainDeferred,
                        #[cfg(feature = "v3-versioned-pair-events")]
                        &mut self.microbiome_resistance_wheel,
                        #[cfg(feature = "v3-versioned-pair-events")]
                        microbiome_resistance_dirty_pairs,
                    );
                }

                if carrier {
                    // In `54513895` (src/rules/mod.rs:5631-5635) the transfer rule
                    // sanitizes the local compartment masks before a successful union. It
                    // leaves any earlier invalid stored bits in place. V3 first repairs
                    // invalid stored state above, preserving the behavior of valid
                    // states, then applies the same local filtering here.
                    let infection_mask = infection.any_mask[infection_idx] & host_mask;
                    let (microbiome_mask, microbiome_profile) =
                        microbiomes.mask_profile(person, bacteria_idx);
                    let microbiome_mask = microbiome_mask & host_mask;
                    if infection_mask != microbiome_mask {
                        mechanism_evaluations += 1;
                        let global_person = self.global_start + person;
                        let draw = splitmix64(
                            seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                                ^ (global_person as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                                ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                                ^ 0x243F_6A88_85A3_08D3,
                        );
                        if unit_f64(draw)
                            < resistance_program
                                .compartment_transfer_probability()
                                .clamp(0.0, 1.0)
                        {
                            let combined_mask = infection_mask | microbiome_mask;
                            if combined_mask != infection_mask {
                                if record_active && b10_old_stored_positive.is_none() {
                                    b10_old_stored_positive =
                                        Some(infection_genotypes.profile_has_any_stored_positive(
                                            bacteria_idx,
                                            infection.profile[infection_idx],
                                        ));
                                }
                                if record_active {
                                    infection_mechanism_tracker.transition(
                                        bacteria_idx,
                                        infection_mask,
                                        combined_mask,
                                    );
                                }
                                if let Some(index) = hgt_donor_index.as_mut() {
                                    index.transition_infection(
                                        person,
                                        bacteria_idx,
                                        infection_mask,
                                        combined_mask,
                                        microbiome_mask,
                                    );
                                }
                                infection.profile[infection_idx] = if record_active {
                                    infection_genotypes.transition_mask_with_context(
                                        program,
                                        bacteria_idx,
                                        infection.profile[infection_idx],
                                        combined_mask,
                                        true,
                                        profile_context,
                                    )
                                } else {
                                    infection_genotypes.transition_retained_mask(
                                        program,
                                        bacteria_idx,
                                        infection.profile[infection_idx],
                                        combined_mask,
                                        true,
                                    )
                                };
                                infection.any_mask[infection_idx] = combined_mask;
                                infection_profile_changed = true;
                            }
                            if combined_mask != microbiome_mask {
                                let profile = microbiome_genotypes.transition_canonical_mask(
                                    program,
                                    bacteria_idx,
                                    microbiome_profile,
                                    microbiome_mask,
                                    combined_mask,
                                );
                                microbiomes.set_mask_profile(
                                    person,
                                    bacteria_idx,
                                    combined_mask,
                                    profile,
                                );
                                #[cfg(not(feature = "v3-versioned-pair-events"))]
                                {
                                    microbiomes.set_reversion_due(
                                        person,
                                        bacteria_idx,
                                        MICROBIOME_REVERSION_UNSCHEDULED,
                                    );
                                    microbiomes.set_resistance_context(
                                        person,
                                        bacteria_idx,
                                        MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
                                    );
                                }
                                #[cfg(feature = "v3-versioned-pair-events")]
                                microbiome_resistance_dirty_pairs.push(microbiome_pair(
                                    person,
                                    bacteria_idx,
                                    program.bacteria_count(),
                                ));
                            }
                        }
                    }
                }

                let global_person = self.global_start + person;
                // BL-03R (revised rule E2): the protective combination
                // counting consumes the record's stored per-drug resistance
                // profile (the v1 any_r values of this infection).
                let resistance_profile =
                    infection_genotypes.profile(bacteria_idx, infection.profile[infection_idx]);
                let transition = resistance_program.infection_transition(
                    program,
                    treatment_program.initial_levels(),
                    bacteria_idx,
                    infection.any_mask[infection_idx],
                    infection.majority_mask[infection_idx],
                    infection.level[infection_idx],
                    infection.syndrome[infection_idx] as usize,
                    exposure_scratch,
                    resistance_profile,
                    infection_resistance_event_seed(seed, timestep, global_person, bacteria_idx),
                );
                mechanism_evaluations = mechanism_evaluations.wrapping_add(transition.evaluations);
                if transition.any_mask != infection.any_mask[infection_idx] {
                    let old_mask = infection.any_mask[infection_idx];
                    let microbiome_mask = if carrier {
                        microbiomes.mask(person, bacteria_idx)
                    } else {
                        0
                    };
                    // Above the threshold, update the mechanism tracker and active
                    // genotype reference together. Lingering records still change their
                    // physical mask and profile through retained references, without
                    // changing active membership or the summary.
                    if record_active && b10_old_stored_positive.is_none() {
                        b10_old_stored_positive =
                            Some(infection_genotypes.profile_has_any_stored_positive(
                                bacteria_idx,
                                infection.profile[infection_idx],
                            ));
                    }
                    if record_active {
                        infection_mechanism_tracker.transition(
                            bacteria_idx,
                            old_mask,
                            transition.any_mask,
                        );
                    }
                    infection.profile[infection_idx] = if record_active {
                        infection_genotypes.transition_mask_with_context(
                            program,
                            bacteria_idx,
                            infection.profile[infection_idx],
                            transition.any_mask,
                            true,
                            profile_context,
                        )
                    } else {
                        // For a lingering record, preserve the canonical ID or the
                        // noncanonical raise-only maximum when updating the retained
                        // reference. Looking up a fresh canonical profile would discard
                        // the stored vector.
                        infection_genotypes.transition_retained_mask(
                            program,
                            bacteria_idx,
                            infection.profile[infection_idx],
                            transition.any_mask,
                            true,
                        )
                    };
                    infection.any_mask[infection_idx] = transition.any_mask;
                    if let Some(index) = hgt_donor_index.as_mut() {
                        index.transition_infection(
                            person,
                            bacteria_idx,
                            old_mask,
                            transition.any_mask,
                            microbiome_mask,
                        );
                    }
                    infection_profile_changed = true;
                }
                infection.majority_mask[infection_idx] = transition.majority_mask;

                if infection_profile_changed
                    && infection.clinical_flags[infection_idx] & INFECTION_ANY_RESISTANCE == 0
                    && infection_genotypes
                        .profile_has_any_positive(bacteria_idx, infection.profile[infection_idx])
                {
                    mark_infection_any_resistance(
                        daily_summary_exchange,
                        infection,
                        self.worker_id,
                        bacteria_idx,
                        infection_idx,
                        infection.level[infection_idx] > INFECTION_EPS,
                        hospitalized,
                    );
                }

                if let Some(old_status) = b10_old_stored_positive {
                    let new_status = infection_genotypes.profile_has_any_stored_positive(
                        bacteria_idx,
                        infection.profile[infection_idx],
                    );
                    current_state::b10_record_resistance_status_changed(
                        daily_summary_exchange,
                        current_state_tracker,
                        self.worker_id,
                        person,
                        old_status,
                        new_status,
                    );
                }

                let profile =
                    infection_genotypes.profile(bacteria_idx, infection.profile[infection_idx]);
                let syndrome_idx = infection.syndrome[infection_idx] as usize;
                // V3's retained-record output projection uses official
                // 13e99a3's strict `level > INFECTION_EPS` predicate (one
                // compare per record). The episode-ownership contract is
                // current upstream `UCL/amr` 2e75f430: every positive record
                // — including a retained below-EPS episode — blocks
                // reacquisition until it retires at exact zero or through
                // immune clearance, so no replacement transaction exists;
                // the stored numerator here is zeroed per record at stage
                // start and recomputed from the retained generation's current
                // genotype and exposures, never reused; owned pairs continue
                // scientific application but emit no S10-S13 observation
                // while the stage begins at or below INFECTION_EPS (the
                // `fields_observable` gate below).
                let fields_observable = infection.level[infection_idx] > INFECTION_EPS;
                // S20 uses the maximum stored-f16 activity across drugs for each record.
                let mut best_activity = 0.0f64;
                let track_output_activity = infection.output_effective_drug_mask.is_some();
                let mut effective_drug_mask = 0u64;
                for exposure in exposure_scratch.iter().copied() {
                    let level = exposure.level;
                    let drug_idx = exposure.drug as usize;
                    let [scientific_activity, _, _, _] = activity_terms(
                        program,
                        bacteria_idx,
                        drug_idx,
                        syndrome_idx,
                        level,
                        profile[drug_idx],
                    );
                    infection.antibiotic_effect[infection_idx] += scientific_activity;

                    if !fields_observable {
                        pairs += 1;
                        continue;
                    }
                    let [applied_activity, max_possible_applied_activity, retained_potency, max_possible_potency] =
                        current_v1_output_activity_terms(
                            program,
                            bacteria_idx,
                            drug_idx,
                            syndrome_idx,
                            level,
                            profile[drug_idx],
                        );
                    best_activity = best_activity.max(applied_activity);
                    if track_output_activity
                        && applied_activity >= EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD
                    {
                        effective_drug_mask |= 1u64 << drug_idx;
                    }
                    self.activity_sum_by_bacteria[bacteria_idx] += applied_activity;
                    self.max_activity_sum_by_bacteria[bacteria_idx] +=
                        max_possible_applied_activity;
                    self.pure_activity_sum_by_bacteria[bacteria_idx] += retained_potency;
                    self.max_pure_activity_sum_by_bacteria[bacteria_idx] += max_possible_potency;
                    pairs += 1;
                }
                // EQ-01 P3 G2: the original model's MDR-TB multidrug bonus
                // (upstream `775ab76` `src/rules/mod.rs:6454-6505`). It is
                // added to the explicit drug effect only, after the per-drug
                // loop, so `progress_infections` scales
                // `(explicit + bonus) * response * min(level, 1)` exactly as
                // upstream. It never reaches the shared per-drug
                // `activity_terms`, the output-only activity planes,
                // `best_activity` (S20), the effective-drug mask, or carriage
                // clearance. Qualification reads this record's current
                // positive-level exposures, actual syndrome and
                // post-transition resistance profile.
                if let Some(bonus) = resistance_program.mdr_tb_multidrug_bonus(
                    program,
                    treatment_program.initial_levels(),
                    bacteria_idx,
                    syndrome_idx,
                    exposure_scratch,
                    profile,
                    infection.antibiotic_effect[infection_idx],
                    timestep,
                ) {
                    infection.antibiotic_effect[infection_idx] += bonus;
                    mdr_tb_multidrug_bonus_applications += 1;
                }
                if let Some(masks) = infection.output_effective_drug_mask.as_mut() {
                    masks[infection_idx] = effective_drug_mask;
                }
                // S19 counts an observable infection once when any residual drug level is
                // positive. S20 also requires maximum stored activity >= 0.5 (`ed0243b4`
                // rules/mod.rs:2315-2325, simulation.rs:86, 4795-4807). Record both at
                // the applied stage so later clearance or resistance changes that day
                // cannot rewrite the observation.
                if fields_observable && !exposure_scratch.is_empty() {
                    daily_summary_exchange.increment_current_state_stock(
                        self.worker_id,
                        DailyCurrentStateField::ExposedInfectionDays,
                        bacteria_idx,
                    );
                    if best_activity >= EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD {
                        daily_summary_exchange.increment_current_state_stock(
                            self.worker_id,
                            DailyCurrentStateField::EffectiveExposedInfectionDays,
                            bacteria_idx,
                        );
                    }
                }
            }
        }
        let mut checksum = pairs.rotate_left(11);
        for bacteria_idx in 0..self.program.bacteria_count() {
            checksum = checksum.rotate_left(7)
                ^ self.activity_sum_by_bacteria[bacteria_idx].to_bits()
                ^ self.max_activity_sum_by_bacteria[bacteria_idx]
                    .to_bits()
                    .rotate_left(13)
                ^ self.pure_activity_sum_by_bacteria[bacteria_idx]
                    .to_bits()
                    .rotate_left(29)
                ^ self.max_pure_activity_sum_by_bacteria[bacteria_idx]
                    .to_bits()
                    .rotate_left(43);
        }
        // Record B22 from actual current therapy as soon as the per-drug
        // masks are complete. Step 11 may now retire the treated infection
        // without erasing the first effective treatment day.
        self.observe_clinical_effective_therapy(timestep);
        (
            pairs,
            mechanism_evaluations,
            deferred_records,
            checksum,
            mdr_tb_multidrug_bonus_applications,
        )
    }

    /// Check eligibility against donor state at the start of the transfer phase, as in
    /// `13e99a3`. The index holds the union of carriage and infection sources for each
    /// `(bacteria, mechanism)`. The phase defers index updates, so the person must
    /// already be a member and satisfy either of these conditions.
    ///
    /// - The infection carried the mechanism and its level is strictly above
    ///   `INFECTION_EPS`. During HGT, levels and record presence remain fixed. Infection
    ///   membership comes from the phase-start index.
    /// - Carriage carries the mechanism and the phase did not add that bit. HGT only adds
    ///   bits. A person already indexed through a below-threshold infection can acquire
    ///   the same bit in an existing carriage record mid-phase. The sparse set of
    ///   carriage additions excludes exactly those new bits until the flush. Other live
    ///   carriage reads still reflect phase start.
    ///
    /// Apply the exact check after the geometric draw. Successive geometric gaps give
    /// independent Bernoulli inclusion at each position. Acceptance draws are keyed by
    /// `(path, person)`, so discarding a candidate whose only source was an infection at
    /// or below `INFECTION_EPS` leaves every valid donor's marginal selection and
    /// evaluation probabilities unchanged in both dense and frontier sampling. Extra
    /// candidates still cost work.
    ///
    /// HGT requires the index. Construction rejects `AMR_V3_HGT_DONOR_INDEX=0`.
    fn hgt_donor_at_phase_start(
        &self,
        person: usize,
        donor_plane: Option<usize>,
        bacteria: usize,
        mechanism: usize,
        bit: u64,
    ) -> bool {
        let (Some(index), Some(plane)) = (self.hgt_donor_index.as_ref(), donor_plane) else {
            return false;
        };
        if !index.union_has(plane, person) {
            return false;
        }
        if index.infection_source_has(plane, person)
            && self
                .person_infections
                .find_bacteria(person, bacteria)
                .is_some_and(|reference| {
                    self.infections[bacteria].level[reference.record as usize] > INFECTION_EPS
                })
        {
            return true;
        }
        self.microbiomes.contains(person, bacteria)
            && self.microbiomes.mask(person, bacteria) & bit != 0
            && !self.hgt_phase_carriage_raises.contains(
                person as u32,
                bacteria as u8,
                mechanism as u8,
            )
    }

    /// The recipient needs a mechanism if an eligible compartment lacks it. Check the
    /// any-mask of an infection above `INFECTION_EPS` and the mask of any present
    /// carriage. With neither compartment eligible, the recipient cannot accept a
    /// transfer. This combines `has_presence` and
    /// `record_hgt_mechanism_in_present_compartments` from `13e99a3`.
    fn hgt_recipient_needs_mechanism(&self, person: usize, bacteria: usize, bit: u64) -> bool {
        if self.active_infections_by_person[person] != 0
            && self
                .person_infections
                .find_bacteria(person, bacteria)
                .is_some_and(|reference| {
                    let record = reference.record as usize;
                    self.infections[bacteria].level[record] > INFECTION_EPS
                        && self.infections[bacteria].any_mask[record] & bit == 0
                })
        {
            return true;
        }
        self.microbiomes.contains(person, bacteria)
            && self.microbiomes.mask(person, bacteria) & bit == 0
    }

    /// Tests count recipient presence when carriage is present or infection level exceeds
    /// `INFECTION_EPS`.
    #[cfg(test)]
    fn hgt_recipient_present(&self, person: usize, bacteria: usize) -> bool {
        if self.microbiomes.contains(person, bacteria) {
            return true;
        }
        self.active_infections_by_person[person] != 0
            && self
                .person_infections
                .find_bacteria(person, bacteria)
                .is_some_and(|reference| {
                    self.infections[bacteria].level[reference.record as usize] > INFECTION_EPS
                })
    }

    /// The donor index stays frozen until the transaction closes. Resolve a
    /// whole contiguous group once, then visit only nonempty paths in order.
    /// All stream positions are local to their path and never feed other paths.
    #[inline]
    fn next_hgt_frontier_path(
        &self,
        cursor: &mut HgtFrontierCursor,
        phase_seed: u64,
    ) -> Option<HgtFrontierPath> {
        let (groups, paths) = self.resistance_program.hgt_dispatch();
        let index = self
            .hgt_donor_index
            .as_ref()
            .expect("v3 HGT donor frontier requires its transition index");
        while cursor.path < paths.len() {
            if cursor.path == cursor.group_end {
                let group = groups[cursor.group];
                cursor.group += 1;
                cursor.group_end = group.end;
                cursor.donor_count =
                    index.frontier_len(group.donor as usize, group.mechanism as usize);
                if cursor.donor_count == 0 {
                    cursor.path = group.end;
                    continue;
                }
                cursor.group_seed = hgt_group_seed(phase_seed, group.donor, group.mechanism);
            }
            let path_idx = cursor.path;
            cursor.path += 1;
            let path = paths[path_idx];
            let path_seed = hgt_path_seed(cursor.group_seed, path.recipient);
            let streams = hgt_streams(path_seed);
            let first = path.first_positions(&self.resistance_program, streams, cursor.donor_count);
            if first.iter().any(|&ordinal| ordinal < cursor.donor_count) {
                return Some(HgtFrontierPath {
                    path_idx,
                    path_seed,
                    streams,
                    first,
                });
            }
        }
        None
    }

    /// Whether `person` is under antibiotic pressure for HGT. Every HGT read of
    /// pressure goes through here, and the ordinal filter loads its pressure
    /// set by the same comparison.
    #[inline(always)]
    fn hgt_antibiotic_pressure(&self, person: usize) -> bool {
        self.treatments
            .activity_over_level(person, HGT_ANTIBIOTIC_PRESSURE_LEVEL)
    }

    /// Projects the hospitalized and antibiotic-pressure sets onto the donor
    /// ordinals of the plane `filter` has entered. A correction stream asks for
    /// this once the plane has discarded as many selects as the projection pass
    /// costs. The phase's first projection loads both sets, by the predicates
    /// the streams apply to a selected donor, from care and treatment state
    /// that the HGT phase never mutates; later planes of the phase reuse them.
    #[cold]
    #[inline(never)]
    fn project_hgt_ordinal_filter(&self, filter: &mut HgtDonorOrdinalFilter) {
        let index = self
            .hgt_donor_index
            .as_ref()
            .expect("v3 HGT donor frontier requires its transition index");
        filter.project(index, |sets| {
            // A stale activity snapshot no longer lines up with the active
            // people, so the set could disagree with the exposures the
            // streams read: the phase keeps resolving every ordinal instead.
            if !self.treatments.activity_snapshot_is_current() {
                return false;
            }
            for &person in self.care_population.hospitalized_people() {
                sets.insert(HGT_FILTER_HOSPITALIZED, person as usize);
            }
            let pressured = self
                .treatments
                .activity_people_over_level(HGT_ANTIBIOTIC_PRESSURE_LEVEL);
            for person in pressured {
                sets.insert(HGT_FILTER_PRESSURE, person as usize);
            }
            true
        });
    }

    /// Witness for a donor ordinal a correction stream rejected without a
    /// select: the donor that select resolves must fail the stream's predicate.
    #[cfg(any(test, debug_assertions))]
    fn assert_hgt_ordinal_outside_set(
        &self,
        set: usize,
        bacteria: usize,
        mechanism: usize,
        position: usize,
    ) {
        let index = self
            .hgt_donor_index
            .as_ref()
            .expect("v3 HGT donor frontier requires its transition index");
        let selected = index.select(bacteria, mechanism, position);
        let person = selected.expect("v3 HGT donor rank/select count diverged") as usize;
        let member = match set {
            HGT_FILTER_HOSPITALIZED => self.care_population.is_hospitalized(person),
            _ => self.hgt_antibiotic_pressure(person),
        };
        assert!(
            !member,
            "v3 HGT ordinal filter rejected donor {person} at ordinal {position} of set {set}"
        );
    }

    fn progress_hgt_uniform(&mut self, timestep: u64, seed: u64) -> (u64, u64, u64, u64) {
        #[cfg(any(test, debug_assertions))]
        if hgt_donor_index_validation_enabled() {
            self.assert_hgt_donor_index_matches_state();
        }
        // Buffer index updates until the end of the phase so donors retain their initial
        // membership without copying the index, clearing planes or scanning the
        // population. Record new carriage bits separately to exclude them from same-phase
        // donation.
        self.hgt_phase_transaction_open = true;
        self.hgt_phase_carriage_raises.clear();
        let mut evaluations = 0u64;
        let mut transfers = 0u64;
        let mut predicate_rejections = 0u64;
        let mut checksum = 0x510E_527F_ADE6_82D1u64;
        let path_count = self.resistance_program.hgt_envelope_paths().len();
        let presence_guard = hgt_presence_guard_enabled();
        let donor_frontier = hgt_donor_frontier_enabled();
        let compiled_geometric = hgt_compiled_geometric_enabled();
        #[cfg(test)]
        let freshen = self.hgt_live_donor_lookup_for_test;
        #[cfg(not(test))]
        let freshen = false;
        let phase_seed = seed
            ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
            ^ (self.global_start as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25);
        let frontier_active = donor_frontier && !freshen;
        let dispatch = frontier_active && compiled_geometric;
        #[cfg(test)]
        let dispatch = dispatch && self.hgt_forced_candidate_positions_for_test.is_empty();
        let mut cursor = HgtFrontierCursor::default();
        let mut candidates = std::mem::take(&mut self.hgt_candidate_people_scratch);
        // Donor planes, hospital stays and treatment activity all stay frozen
        // until the transaction closes, so a correction stream may reject a
        // donor outside its set by ordinal instead of resolving it by select.
        // The filter lives exactly this phase: it is returned to the index
        // before the buffered transitions publish, and the next phase loads
        // its sets afresh.
        let mut ordinal_filter = match self.hgt_donor_index.as_mut() {
            Some(index) => index.begin_ordinal_filter(),
            None => HgtDonorOrdinalFilter::default(),
        };
        while cursor.path < path_count {
            let launch = if dispatch {
                let Some(next) = self.next_hgt_frontier_path(&mut cursor, phase_seed) else {
                    break;
                };
                Some(next)
            } else {
                cursor.path += 1;
                None
            };
            let path_idx = launch
                .as_ref()
                .map_or(cursor.path - 1, |work| work.path_idx);
            let path = self.resistance_program.hgt_envelope_paths()[path_idx];
            let donor_bacteria = path.donor_bacteria as usize;
            let recipient_bacteria = path.recipient_bacteria as usize;
            let mechanism = path.mechanism as usize;
            let bit = 1u64 << mechanism;
            let donor_plane = self
                .hgt_donor_index
                .as_ref()
                .and_then(|index| index.plane_of(donor_bacteria, mechanism));
            #[cfg(test)]
            let forcing_active = self
                .hgt_forced_candidate_positions_for_test
                .iter()
                .any(|&(forced_path, _)| forced_path as usize == path_idx);
            #[cfg(not(test))]
            let forcing_active = false;
            let donor_count = if launch.is_some() {
                cursor.donor_count
            } else if frontier_active {
                let count = self
                    .hgt_donor_index
                    .as_ref()
                    .expect("v3 HGT donor frontier requires its transition index")
                    .frontier_len(donor_bacteria, mechanism);
                if count == 0 && !forcing_active {
                    continue;
                }
                count
            } else {
                0
            };
            let path_seed = launch.as_ref().map_or_else(
                || {
                    hgt_path_seed(
                        hgt_group_seed(phase_seed, path.donor_bacteria, path.mechanism),
                        path.recipient_bacteria,
                    )
                },
                |work| work.path_seed,
            );
            candidates.clear();
            if forcing_active {
                // Tests force only geometric inclusion. The frontier selector still uses
                // rank/select to map positions to people and returns no candidate for an
                // empty plane. Dense and live-mask scans use the position as the person
                // index.
                #[cfg(test)]
                for &(forced_path, position) in self
                    .hgt_forced_candidate_positions_for_test
                    .iter()
                    .filter(|&&(forced_path, _)| forced_path as usize == path_idx)
                {
                    let _ = forced_path;
                    let selected = if frontier_active {
                        self.hgt_donor_index.as_ref().and_then(|index| {
                            index.select(donor_bacteria, mechanism, position as usize)
                        })
                    } else {
                        ((position as usize) < self.people).then_some(position)
                    };
                    if let Some(person) = selected {
                        candidates.push(person);
                    }
                }
            } else if frontier_active {
                let streams = launch
                    .as_ref()
                    .map_or_else(|| hgt_streams(path_seed), |x| x.streams);
                let first = |i: usize, table, probability: f64, inverse| {
                    if let Some(work) = &launch {
                        work.first[i]
                    } else if probability <= 0.0 {
                        donor_count
                    } else {
                        hgt_geometric_failures(
                            compiled_geometric,
                            &self.resistance_program,
                            table,
                            streams[i],
                            probability,
                            inverse,
                            donor_count,
                        )
                    }
                };
                append_hgt_donor_candidates(
                    &mut candidates,
                    self.hgt_donor_index
                        .as_ref()
                        .expect("v3 HGT donor frontier requires its transition index"),
                    donor_bacteria,
                    mechanism,
                    &self.resistance_program,
                    path.baseline_geometric_table,
                    path.baseline_probability,
                    path.baseline_inverse_log_failure,
                    compiled_geometric,
                    streams[0],
                    first(
                        0,
                        path.baseline_geometric_table,
                        path.baseline_probability,
                        path.baseline_inverse_log_failure,
                    ),
                    donor_count,
                );
                // Both correction streams keep only donors inside a small
                // person-space set. Until this plane has discarded enough
                // selects to pay for a projection the filter admits every
                // ordinal; afterwards it rejects exactly the donors outside
                // the set without resolving them, so only members reach
                // select. Debug builds witness both decisions. Stream draws
                // never depend on the filter.
                ordinal_filter.enter_plane(donor_plane);
                if path.hospital_correction_probability > 0.0 {
                    let mut stream = streams[1];
                    let mut position = first(
                        1,
                        path.hospital_correction_geometric_table,
                        path.hospital_correction_probability,
                        path.hospital_correction_inverse_log_failure,
                    );
                    while position < donor_count {
                        if ordinal_filter.may_contain(HGT_FILTER_HOSPITALIZED, position) {
                            let person = self
                                .hgt_donor_index
                                .as_ref()
                                .expect("v3 HGT donor frontier requires its transition index")
                                .select(donor_bacteria, mechanism, position)
                                .expect("v3 HGT donor rank/select count diverged")
                                as usize;
                            if self.care_population.is_hospitalized(person) {
                                candidates.push(person as u32);
                            } else if ordinal_filter.charge_discarded_select() {
                                self.project_hgt_ordinal_filter(&mut ordinal_filter);
                            }
                        } else {
                            #[cfg(any(test, debug_assertions))]
                            self.assert_hgt_ordinal_outside_set(
                                HGT_FILTER_HOSPITALIZED,
                                donor_bacteria,
                                mechanism,
                                position,
                            );
                        }
                        stream = splitmix64(stream);
                        position =
                            position
                                .saturating_add(1)
                                .saturating_add(hgt_geometric_failures(
                                    compiled_geometric,
                                    &self.resistance_program,
                                    path.hospital_correction_geometric_table,
                                    stream,
                                    path.hospital_correction_probability,
                                    path.hospital_correction_inverse_log_failure,
                                    donor_count,
                                ));
                    }
                }
                if path.antibiotic_correction_max_probability > 0.0 {
                    let mut stream = streams[2];
                    let mut position = first(
                        2,
                        path.antibiotic_correction_max_geometric_table,
                        path.antibiotic_correction_max_probability,
                        path.antibiotic_correction_max_inverse_log_failure,
                    );
                    while position < donor_count {
                        if ordinal_filter.may_contain(HGT_FILTER_PRESSURE, position) {
                            let person = self
                                .hgt_donor_index
                                .as_ref()
                                .expect("v3 HGT donor frontier requires its transition index")
                                .select(donor_bacteria, mechanism, position)
                                .expect("v3 HGT donor rank/select count diverged")
                                as usize;
                            if self.hgt_antibiotic_pressure(person) {
                                let correction = if self.care_population.is_hospitalized(person) {
                                    path.hospital_antibiotic_correction_probability
                                } else {
                                    path.antibiotic_correction_probability
                                };
                                let keep = correction >= path.antibiotic_correction_max_probability
                                    || unit_f64(splitmix64(
                                        stream
                                            ^ (person as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                                            ^ 0x4528_21E6_38D0_1377,
                                    )) < correction / path.antibiotic_correction_max_probability;
                                if keep {
                                    candidates.push(person as u32);
                                }
                            } else if ordinal_filter.charge_discarded_select() {
                                self.project_hgt_ordinal_filter(&mut ordinal_filter);
                            }
                        } else {
                            #[cfg(any(test, debug_assertions))]
                            self.assert_hgt_ordinal_outside_set(
                                HGT_FILTER_PRESSURE,
                                donor_bacteria,
                                mechanism,
                                position,
                            );
                        }
                        stream = splitmix64(stream);
                        position =
                            position
                                .saturating_add(1)
                                .saturating_add(hgt_geometric_failures(
                                    compiled_geometric,
                                    &self.resistance_program,
                                    path.antibiotic_correction_max_geometric_table,
                                    stream,
                                    path.antibiotic_correction_max_probability,
                                    path.antibiotic_correction_max_inverse_log_failure,
                                    donor_count,
                                ));
                    }
                }
            } else {
                append_hgt_dense_candidates(
                    &mut candidates,
                    self.people,
                    &self.resistance_program,
                    path.baseline_geometric_table,
                    path.baseline_probability,
                    path.baseline_inverse_log_failure,
                    compiled_geometric,
                    splitmix64(path_seed ^ 0x243F_6A88_85A3_08D3),
                );
                append_hgt_frontier_candidates(
                    &mut candidates,
                    self.care_population.hospitalized_people(),
                    &self.resistance_program,
                    path.hospital_correction_geometric_table,
                    path.hospital_correction_probability,
                    path.hospital_correction_inverse_log_failure,
                    compiled_geometric,
                    splitmix64(path_seed ^ 0x1319_8A2E_0370_7344),
                );
                if path.antibiotic_correction_max_probability > 0.0 {
                    let active_people = self.treatments.active_people();
                    let mut stream = splitmix64(path_seed ^ 0xA409_3822_299F_31D0);
                    let mut position = hgt_geometric_failures(
                        compiled_geometric,
                        &self.resistance_program,
                        path.antibiotic_correction_max_geometric_table,
                        stream,
                        path.antibiotic_correction_max_probability,
                        path.antibiotic_correction_max_inverse_log_failure,
                        active_people.len(),
                    );
                    while position < active_people.len() {
                        let person = active_people[position] as usize;
                        if self.hgt_antibiotic_pressure(person) {
                            let correction = if self.care_population.is_hospitalized(person) {
                                path.hospital_antibiotic_correction_probability
                            } else {
                                path.antibiotic_correction_probability
                            };
                            let keep = correction >= path.antibiotic_correction_max_probability
                                || unit_f64(splitmix64(
                                    stream
                                        ^ (person as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                                        ^ 0x4528_21E6_38D0_1377,
                                )) < correction / path.antibiotic_correction_max_probability;
                            if keep {
                                candidates.push(person as u32);
                            }
                        }
                        stream = splitmix64(stream);
                        position =
                            position
                                .saturating_add(1)
                                .saturating_add(hgt_geometric_failures(
                                    compiled_geometric,
                                    &self.resistance_program,
                                    path.antibiotic_correction_max_geometric_table,
                                    stream,
                                    path.antibiotic_correction_max_probability,
                                    path.antibiotic_correction_max_inverse_log_failure,
                                    active_people.len(),
                                ));
                    }
                }
            }
            candidates.sort_unstable();
            candidates.dedup();
            #[cfg(test)]
            {
                self.hgt_candidate_scratch_high_water_for_test = self
                    .hgt_candidate_scratch_high_water_for_test
                    .max(candidates.len());
                self.hgt_candidate_scratch_capacity_high_water_for_test = self
                    .hgt_candidate_scratch_capacity_high_water_for_test
                    .max(candidates.capacity());
            }
            evaluations = evaluations.wrapping_add(candidates.len() as u64);

            for &person_u32 in &candidates {
                let person = person_u32 as usize;
                let global_person = self.global_start + person;
                if presence_guard
                    && !self.hgt_recipient_needs_mechanism(person, recipient_bacteria, bit)
                {
                    continue;
                }
                // The `13e99a3` donor check combines phase-start membership with state
                // that is constant throughout the phase. Tests can substitute a live
                // lookup to expose same-day retransmission.
                #[cfg(test)]
                let donor_valid = if self.hgt_live_donor_lookup_for_test {
                    self.hgt_has_bacteria_mechanism(person, donor_bacteria, bit)
                } else {
                    self.hgt_donor_at_phase_start(
                        person,
                        donor_plane,
                        donor_bacteria,
                        mechanism,
                        bit,
                    )
                };
                #[cfg(not(test))]
                let donor_valid = self.hgt_donor_at_phase_start(
                    person,
                    donor_plane,
                    donor_bacteria,
                    mechanism,
                    bit,
                );
                if !donor_valid {
                    // Count each rejection by the phase-start check. The live-lookup test
                    // bypasses that check.
                    #[cfg(test)]
                    let count_rejection = !self.hgt_live_donor_lookup_for_test;
                    #[cfg(not(test))]
                    let count_rejection = true;
                    if count_rejection {
                        predicate_rejections += 1;
                    }
                    continue;
                }
                let Some(donor) = self.hgt_bacteria_state(person, donor_bacteria) else {
                    continue;
                };
                let Some(mut recipient) = self.hgt_bacteria_state(person, recipient_bacteria)
                else {
                    continue;
                };
                // Official `908338e` per-compartment receipt: each eligible
                // present compartment that lacks the mechanism receives it.
                // The transfer is skipped only when no eligible compartment
                // needs it (the true-duplicate case).
                let infection_needs = recipient.has_infection()
                    && recipient.infection_above_eps
                    && recipient.infection_mask & bit == 0;
                let carriage_needs =
                    recipient.has_microbiome() && recipient.microbiome_mask & bit == 0;
                if !infection_needs && !carriage_needs {
                    continue;
                }
                // Donation context is read live but is phase-invariant: the
                // HGT phase never mutates levels, record presence,
                // syndromes, or majority masks, and a carried mechanism
                // cannot be re-received (duplicate suppression), so these
                // equal the official pre-phase snapshot values exactly.
                let donor_has_infection = donor.has_infection() && donor.infection_above_eps;
                let recipient_has_infection =
                    recipient.has_infection() && recipient.infection_above_eps;
                let donor_majority_infection =
                    donor_has_infection && (donor.majority_mask & donor.infection_mask & bit) != 0;
                let donor_compartment = self.resistance_program.presence_compartment_mask(
                    donor_bacteria,
                    donor.has_microbiome(),
                    donor_has_infection.then_some(donor.syndrome as usize),
                );
                let recipient_compartment = self.resistance_program.presence_compartment_mask(
                    recipient_bacteria,
                    recipient.has_microbiome(),
                    recipient_has_infection.then_some(recipient.syndrome as usize),
                );
                let shared = donor_compartment & recipient_compartment;
                if shared == 0 {
                    continue;
                }
                let hospitalized = self.care_population.is_hospitalized(person);
                let antibiotic_pressure = self.hgt_antibiotic_pressure(person);
                let envelope = match (hospitalized, antibiotic_pressure) {
                    (false, false) => path.baseline_probability,
                    (true, false) => path.hospital_envelope_probability,
                    (false, true) => path.antibiotic_envelope_probability,
                    (true, true) => path.hospital_antibiotic_envelope_probability,
                };
                let actual = self.resistance_program.hgt_mechanism_probability(
                    donor_bacteria,
                    recipient_bacteria,
                    donor_majority_infection,
                    hospitalized,
                    antibiotic_pressure,
                    donor_has_infection,
                    recipient_has_infection,
                    shared,
                );
                debug_assert!(actual <= envelope + 16.0 * f64::EPSILON);
                let accept_draw = splitmix64(
                    path_seed
                        ^ (global_person as u64).wrapping_mul(0xBBE0_5633_03A4_61A5)
                        ^ 0xDB4F_0B91_75AE_2165,
                );
                if actual > 0.0 && unit_f64(accept_draw) < (actual / envelope).clamp(0.0, 1.0) {
                    recipient.added_mask = bit;
                    self.hgt_state_scratch.clear();
                    self.hgt_state_scratch.push(recipient);
                    self.commit_hgt_transfers(person);
                    transfers += 1;
                    checksum = checksum.rotate_left(11)
                        ^ global_person as u64
                        ^ (donor_bacteria as u64).rotate_left(17)
                        ^ (recipient_bacteria as u64).rotate_left(31)
                        ^ bit.rotate_left(43);
                }
            }
        }
        candidates.clear();
        self.hgt_candidate_people_scratch = candidates;
        if let Some(index) = self.hgt_donor_index.as_mut() {
            index.end_ordinal_filter(ordinal_filter);
        }
        // The phase transaction closes and the buffered transitions publish
        // only now: mechanisms received during the phase become
        // donor-eligible for the next simulation day, never during it.
        self.hgt_phase_transaction_open = false;
        self.flush_hgt_index_updates();
        self.hgt_phase_carriage_raises.clear();
        #[cfg(any(test, debug_assertions))]
        if hgt_donor_index_validation_enabled() {
            self.assert_hgt_donor_index_matches_state();
        }
        checksum ^= evaluations.rotate_left(37) ^ transfers.rotate_left(53);
        (evaluations, transfers, predicate_rejections, checksum)
    }

    /// Replays every buffered index transition in exact commit order after
    /// the phase's last path. The replay is the same transition sequence the
    /// immediate (non-transactional) contract would have applied, so the
    /// published index equals live state once the flush returns.
    fn flush_hgt_index_updates(&mut self) {
        let mut buffered = std::mem::take(&mut self.hgt_buffered_index_updates);
        if let Some(index) = self.hgt_donor_index.as_mut() {
            for update in buffered.drain(..) {
                let person = update.person as usize;
                let bacteria = update.bacteria as usize;
                if update.infection_new != update.infection_old {
                    index.transition_infection(
                        person,
                        bacteria,
                        update.infection_old,
                        update.infection_new,
                        update.microbiome_old,
                    );
                }
                if update.microbiome_new != update.microbiome_old {
                    index.transition_microbiome(
                        person,
                        bacteria,
                        update.microbiome_old,
                        update.microbiome_new,
                        update.has_infection,
                    );
                }
            }
        } else {
            buffered.clear();
        }
        self.hgt_buffered_index_updates = buffered;
    }

    fn assert_hgt_donor_index_matches_state(&self) {
        let index = self
            .hgt_donor_index
            .as_ref()
            .expect("CurrentDemography comparison requires the HGT donor authority");
        let mechanism_count = self.program.mechanism_count();
        let mut validated = vec![false; self.program.bacteria_count() * mechanism_count];
        for path in self.resistance_program.hgt_envelope_paths() {
            let mechanism = path.mechanism as usize;
            let bacteria = path.donor_bacteria as usize;
            let pair = bacteria * mechanism_count + mechanism;
            if std::mem::replace(&mut validated[pair], true) {
                continue;
            }
            let bit = 1u64 << mechanism;
            let mut expected_count = 0usize;
            for person in 0..self.people {
                let expected = self.hgt_has_bacteria_mechanism(person, bacteria, bit);
                expected_count += usize::from(expected);
                assert_eq!(
                    index.has_mechanism(person, bacteria, mechanism),
                    expected,
                    "HGT donor index drift: person={person} bacteria={bacteria} mechanism={mechanism}"
                );
            }
            assert_eq!(index.frontier_len(bacteria, mechanism), expected_count);
        }
    }

    #[inline]
    fn hgt_has_bacteria_mechanism(&self, person: usize, bacteria: usize, bit: u64) -> bool {
        if self.microbiomes.contains(person, bacteria)
            && self.microbiomes.mask(person, bacteria) & bit != 0
        {
            return true;
        }
        if self.active_infections_by_person[person] == 0 {
            return false;
        }
        self.person_infections
            .find_bacteria(person, bacteria)
            .is_some_and(|reference| {
                self.infections[bacteria].any_mask[reference.record as usize] & bit != 0
            })
    }

    fn hgt_bacteria_state(&self, person: usize, bacteria: usize) -> Option<HgtBacteriaState> {
        let mut state = HgtBacteriaState::new(bacteria as u8);
        if self.microbiomes.contains(person, bacteria) {
            state.microbiome_record = self
                .microbiomes
                .pair(person, bacteria)
                .try_into()
                .expect("v3 microbiome pair exceeds u32");
            state.microbiome_mask = self.microbiomes.mask(person, bacteria);
        }
        if let Some(reference) = self.person_infections.find_bacteria(person, bacteria) {
            let record = reference.record as usize;
            state.infection_record = reference.record;
            state.infection_mask = self.infections[bacteria].any_mask[record];
            state.majority_mask = self.infections[bacteria].majority_mask[record];
            state.syndrome = self.infections[bacteria].syndrome[record];
            state.infection_above_eps = self.infections[bacteria].level[record] > INFECTION_EPS;
        }
        (state.has_microbiome() || state.has_infection()).then_some(state)
    }

    fn commit_hgt_transfers(&mut self, person: usize) {
        for state in self.hgt_state_scratch.iter().copied() {
            if state.added_mask == 0 {
                continue;
            }
            let bacteria = state.bacteria as usize;
            // Under `13e99a3`, an infection receives the mechanism only above
            // `INFECTION_EPS`. Carriage receives it whenever present. Evaluation ensures
            // at least one compartment accepts.
            let publish_infection = state.has_infection() && state.infection_above_eps;
            if publish_infection {
                let record = state.infection_record as usize;
                let old_mask = self.infections[bacteria].any_mask[record];
                let new_mask = old_mask | state.added_mask;
                if new_mask != old_mask {
                    let old_stored_positive =
                        self.infection_genotypes.profile_has_any_stored_positive(
                            bacteria,
                            self.infections[bacteria].profile[record],
                        );
                    self.infection_mechanism_tracker
                        .transition(bacteria, old_mask, new_mask);
                    let profile = self.infection_genotypes.transition_mask_with_context(
                        &self.program,
                        bacteria,
                        self.infections[bacteria].profile[record],
                        new_mask,
                        true,
                        InfectionProfileContext {
                            hospital_acquired: self.infections[bacteria].clinical_flags[record]
                                & INFECTION_HOSPITAL_ACQUIRED
                                != 0,
                            hospitalized: self.care_population.is_hospitalized(person),
                        },
                    );
                    self.infections[bacteria].profile[record] = profile;
                    self.infections[bacteria].any_mask[record] = new_mask;
                    let new_stored_positive = self
                        .infection_genotypes
                        .profile_has_any_stored_positive(bacteria, profile);
                    current_state::b10_record_resistance_status_changed(
                        &self.daily_summary_exchange,
                        &mut self.current_state,
                        self.worker_id,
                        person,
                        old_stored_positive,
                        new_stored_positive,
                    );
                    if self.infections[bacteria].clinical_flags[record] & INFECTION_ANY_RESISTANCE
                        == 0
                        && self
                            .infection_genotypes
                            .profile_has_any_positive(bacteria, profile)
                    {
                        let above_eps = self.infections[bacteria].level[record] > INFECTION_EPS;
                        let hospitalized = self.care_population.is_hospitalized(person);
                        mark_infection_any_resistance(
                            &self.daily_summary_exchange,
                            &mut self.infections[bacteria],
                            self.worker_id,
                            bacteria,
                            record,
                            above_eps,
                            hospitalized,
                        );
                    }
                }
            }
            if state.has_microbiome() {
                let (old_mask, old_profile) = self.microbiomes.mask_profile(person, bacteria);
                let new_mask = old_mask | state.added_mask;
                if new_mask != old_mask {
                    let profile = self.microbiome_genotypes.transition_canonical_mask(
                        &self.program,
                        bacteria,
                        old_profile,
                        old_mask,
                        new_mask,
                    );
                    self.microbiomes
                        .set_mask_profile(person, bacteria, new_mask, profile);
                    #[cfg(not(feature = "v3-versioned-pair-events"))]
                    {
                        self.microbiomes.set_reversion_due(
                            person,
                            bacteria,
                            MICROBIOME_REVERSION_UNSCHEDULED,
                        );
                        self.microbiomes.set_resistance_context(
                            person,
                            bacteria,
                            MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
                        );
                    }
                    #[cfg(feature = "v3-versioned-pair-events")]
                    self.microbiome_resistance_dirty_pairs.push(microbiome_pair(
                        person,
                        bacteria,
                        self.program.bacteria_count(),
                    ));
                }
            }
            let infection_new = if publish_infection {
                state.infection_mask | state.added_mask
            } else {
                state.infection_mask
            };
            let microbiome_new = if state.has_microbiome() {
                state.microbiome_mask | state.added_mask
            } else {
                state.microbiome_mask
            };
            if infection_new == state.infection_mask && microbiome_new == state.microbiome_mask {
                continue;
            }
            // During the phase, buffer the index transition until the final flush to keep
            // donor membership fixed. Direct calls outside the phase update the index
            // immediately.
            if self.hgt_phase_transaction_open {
                // Record each new carriage bit so the donor check can exclude it until
                // the index flush.
                if microbiome_new != state.microbiome_mask {
                    self.hgt_phase_carriage_raises.insert(
                        person as u32,
                        state.bacteria,
                        state.added_mask.trailing_zeros() as u8,
                    );
                    #[cfg(test)]
                    {
                        self.hgt_carriage_raises_high_water_for_test = self
                            .hgt_carriage_raises_high_water_for_test
                            .max(self.hgt_phase_carriage_raises.len());
                    }
                }
                self.hgt_buffered_index_updates
                    .push(BufferedHgtIndexUpdate {
                        person: person as u32,
                        bacteria: state.bacteria,
                        has_infection: state.has_infection(),
                        infection_old: state.infection_mask,
                        infection_new,
                        microbiome_old: state.microbiome_mask,
                        microbiome_new,
                    });
                #[cfg(test)]
                {
                    self.hgt_buffered_index_high_water_for_test = self
                        .hgt_buffered_index_high_water_for_test
                        .max(self.hgt_buffered_index_updates.len());
                    self.hgt_buffered_capacity_high_water_for_test = self
                        .hgt_buffered_capacity_high_water_for_test
                        .max(self.hgt_buffered_index_updates.capacity());
                }
            } else if let Some(index) = self.hgt_donor_index.as_mut() {
                if infection_new != state.infection_mask {
                    index.transition_infection(
                        person,
                        bacteria,
                        state.infection_mask,
                        infection_new,
                        state.microbiome_mask,
                    );
                }
                if microbiome_new != state.microbiome_mask {
                    index.transition_microbiome(
                        person,
                        bacteria,
                        state.microbiome_mask,
                        microbiome_new,
                        state.has_infection(),
                    );
                }
            }
        }
    }

    fn progress_immunodeficiency(
        &mut self,
        timestep: u64,
        seed: u64,
    ) -> ImmunodeficiencyProgressReport {
        let age_delta = self.age_delta_at(timestep);
        let mut changed = std::mem::take(&mut self.lifecycle_changed_people);
        let report = self.immunodeficiency_scheduler.progress(
            timestep,
            seed ^ 0x3C6E_F372_FE94_F82B,
            &mut self.immunodeficient_by_person,
            &self.alive_by_person,
            &self.age_days_at_anchor_by_person,
            age_delta,
            &self.lifecycle_program,
            &mut changed,
        );
        self.immunodeficient_people = self
            .immunodeficient_people
            .checked_add(report.onsets as usize)
            .and_then(|count| count.checked_sub(report.recoveries as usize))
            .expect("v3 immunodeficient population counter drifted");
        for &person_u32 in &changed {
            let person = person_u32 as usize;
            self.refresh_person_host_context(person, timestep);
            self.update_mortality_context(person, timestep);
            self.mark_treatment_context_dirty(person);
        }
        self.lifecycle_changed_people = changed;
        self.lifecycle_changed_people.clear();
        report
    }

    fn progress_host_age_transitions(&mut self, timestep: u64) -> u64 {
        let mut changed = std::mem::take(&mut self.lifecycle_changed_people);
        let exchange = &self.daily_summary_exchange;
        let travel = &self.travel_population;
        let living_regions = &self.region_living_by_person;
        let global_start = self.global_start;
        let worker_id = self.worker_id;
        let transitions = self.age_transition_scheduler.progress(
            timestep,
            &self.alive_by_person,
            &mut changed,
            |person, threshold| {
                current_state::regional_age_changed(
                    exchange,
                    worker_id,
                    resolved_v1_output_region(
                        travel.current_region(person),
                        living_regions[person],
                        global_start + person,
                    ),
                    threshold - 1,
                    threshold,
                );
            },
        );
        for &person_u32 in &changed {
            self.refresh_person_host_context(person_u32 as usize, timestep);
        }
        self.lifecycle_changed_people = changed;
        self.lifecycle_changed_people.clear();
        transitions
    }

    fn progress_birth_vaccinations(
        &mut self,
        active_day: u64,
        seed: u64,
    ) -> BirthVaccinationReport {
        let due = std::mem::take(&mut self.birth_vaccination_due);
        let report = apply_birth_cohort_vaccination(
            &mut self.acquisition_population,
            &self.program,
            &due,
            active_day,
            seed,
        );
        self.birth_vaccination_due = due;
        self.birth_vaccination_due.clear();
        report
    }

    fn progress_births(&mut self, timestep: u64, seed: u64) -> u64 {
        let mut births = std::mem::take(&mut self.birth_scratch);
        let count = self.birth_calendar.progress(timestep, &mut births);
        for &person_u32 in &births {
            let person = person_u32 as usize;
            debug_assert_eq!(self.alive_by_person[person], 0);
            debug_assert_eq!(self.death_day_by_person[person], u32::MAX);
            self.alive_by_person[person] = 1;
            self.alive_people += 1;
            self.unborn_people -= 1;
            if self.immunodeficient_by_person[person] != IMMUNODEFICIENCY_NONE {
                self.immunodeficient_people += 1;
            }

            let hospitalized = self.hospitalized_at_activation_by_person[person] != 0;
            self.care_population.activate_person(
                person,
                hospitalized,
                self.age_days_at_anchor_by_person[person],
                timestep,
            );
            if hospitalized {
                let discharge_allowed = self.care_program.discharge_allowed(
                    regimen::needs_inpatient_care(
                        &self.person_infections,
                        &self.infections,
                        person,
                    ),
                    self.sepsis_infections_by_person[person],
                    self.discharge_blocking_drugs_by_person[person],
                );
                self.care_population.set_discharge_eligibility(
                    person,
                    discharge_allowed,
                    timestep.saturating_add(1).min(u32::MAX as u64) as u32,
                    seed ^ 0xA54F_F53A_5F1D_36F1,
                    &self.care_program,
                );
            }
            self.travel_population.activate_person(person, hospitalized);
            let effective_region = self.v1_output_region(person);
            if self.daily_summary.enabled() {
                self.schema6_classification_tags
                    .entry(person)
                    .or_insert((effective_region, false));
            }
            current_state::seed_person_current_mask(
                &self.daily_summary_exchange,
                self.worker_id,
                self.treatments.current_mask(person),
                effective_region,
                self.program.drug_count(),
            );
            current_state::seed_person_regional_demography(
                &self.daily_summary_exchange,
                self.worker_id,
                effective_region,
                0,
                hospitalized,
            );
            self.refresh_person_host_context(person, timestep);
            self.acquisition_population
                .set_alive(person, true, &self.acquisition_envelopes);
            self.update_mortality_context(person, timestep);
            self.mortality_population
                .activate_person(person, timestep, 0);
            self.age_transition_scheduler
                .activate_newborn(person, timestep);
            self.immunodeficiency_scheduler.activate_person(
                person,
                timestep.saturating_add(1),
                seed ^ 0x4528_21E6_38D0_1377,
                self.immunodeficient_by_person[person],
                &self.lifecycle_program,
            );
            let treatment_context = self.treatment_initiation_context(person);
            self.treatment_initiation_index
                .activate_person(person, treatment_context);

            // The original engine returns immediately on the day age -1 becomes 0.
            // The newborn enters every disease frontier only after that day's work.
        }
        self.birth_vaccination_due.extend_from_slice(&births);
        self.birth_scratch = births;
        self.birth_scratch.clear();
        count
    }

    fn progress_travel(&mut self, timestep: u64, seed: u64) -> TravelProgressReport {
        let mut changed = std::mem::take(&mut self.lifecycle_changed_people);
        let age_delta = self.age_delta_at(timestep);
        let age_at_anchor = &self.age_days_at_anchor_by_person;
        let living_regions = &self.region_living_by_person;
        let global_start = self.global_start;
        let treatments = &self.treatments;
        let care_population = &self.care_population;
        let output_tags = &mut self.schema6_classification_tags;
        let collect_output = self.daily_summary.enabled();
        let exchange = &self.daily_summary_exchange;
        let worker_id = self.worker_id;
        let drug_count = self.program.drug_count();
        let report = self.travel_population.progress(
            timestep,
            seed ^ 0xBE54_66CF_34E9_0C6C,
            &self.lifecycle_program,
            &mut changed,
            |person, previous_region, current_region| {
                let previous_region = resolved_v1_output_region(
                    previous_region,
                    living_regions[person],
                    global_start + person,
                );
                let current_region = resolved_v1_output_region(
                    current_region,
                    living_regions[person],
                    global_start + person,
                );
                if collect_output {
                    output_tags
                        .entry(person)
                        .or_insert((previous_region, care_population.is_hospitalized(person)));
                }
                current_state::effective_region_changed(
                    exchange,
                    worker_id,
                    previous_region,
                    current_region,
                    age_at_delta(age_at_anchor[person], age_delta),
                    care_population.is_hospitalized(person),
                    treatments.current_mask(person),
                    drug_count,
                );
            },
        );
        for &person_u32 in &changed {
            let person = person_u32 as usize;
            let age = age_at_delta(self.age_days_at_anchor_by_person[person], age_delta);
            let context = AcquisitionPersonContext::from_person_values(
                self.travel_population.current_region(person),
                self.region_living_by_person[person],
                age.min(i32::MAX as u32) as i32,
                self.care_population.is_hospitalized(person),
            );
            let disruption = self.acquisition_population.disruption(person);
            self.acquisition_population.update_context_and_disruption(
                person,
                context,
                disruption,
                &self.acquisition_envelopes,
            );
            self.mark_treatment_context_dirty(person);
        }
        self.lifecycle_changed_people = changed;
        self.lifecycle_changed_people.clear();
        report
    }

    fn refresh_person_host_context(&mut self, person: usize, timestep: u64) {
        let age = age_at_delta(
            self.age_days_at_anchor_by_person[person],
            self.age_delta_at(timestep),
        );
        let acquisition_context = AcquisitionPersonContext::from_person_values(
            self.travel_population.current_region(person),
            self.region_living_by_person[person],
            age.min(i32::MAX as u32) as i32,
            self.care_population.is_hospitalized(person),
        );
        let disruption = self.acquisition_population.disruption(person);
        self.acquisition_population.update_context_and_disruption(
            person,
            acquisition_context,
            disruption,
            &self.acquisition_envelopes,
        );
        let immunodeficient = self.immunodeficient_by_person[person] != IMMUNODEFICIENCY_NONE;
        let growth_multiplier = self.program.bacteria_growth_age_multiplier()
            [infection_growth_age_bucket(age)]
            * if immunodeficient {
                self.program.bacteria_growth_immunodeficiency_multiplier()
            } else {
                1.0
            };
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            let syndrome = self.infections[bacteria].syndrome[record] as usize;
            self.infections[bacteria].baseline_change[record] = self.program.bacteria_base_growth()
                [bacteria]
                * growth_multiplier
                * self.program.syndrome_growth_multiplier()[syndrome];
            self.infections[bacteria].clearance_base_log_odds[record] =
                self.program.clearance_base_log_odds()
                    + self.program.clearance_bacteria_log_odds_adjustment()[bacteria]
                    + self.program.clearance_age_log_odds_by_age_bucket()
                        [acquisition_context.age_bucket as usize]
                    + if immunodeficient {
                        self.program.clearance_immunodeficient_log_odds_adjustment()
                    } else {
                        0.0
                    };
        }
    }

    fn set_person_infection_hospitalized(&mut self, person: usize, hospitalized: bool) {
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            let profile = self.infections[bacteria].profile[record];
            // Only active profiles contribute to hospital pair context. A lingering
            // record retains its profile and re-enters with the current care location
            // when it rises above the threshold.
            if self.infections[bacteria].level[record] > INFECTION_EPS {
                self.infection_genotypes
                    .set_profile_hospitalized(bacteria, profile, hospitalized);
            }
            // S24 in `13e99a3` uses current care location. On admission or discharge,
            // move all above-epsilon records for this person between community and
            // hospital stocks.
            if self.infections[bacteria].level[record] > INFECTION_EPS {
                if hospitalized {
                    self.daily_summary_exchange
                        .increment_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::CurrentlyHospitalizedInfections,
                            bacteria,
                        );
                } else {
                    self.daily_summary_exchange
                        .decrement_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::CurrentlyHospitalizedInfections,
                            bacteria,
                        );
                }
                if self.infections[bacteria].clinical_flags[record] & INFECTION_ANY_RESISTANCE != 0
                {
                    if hospitalized {
                        self.daily_summary_exchange
                            .increment_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections,
                            bacteria,
                        );
                    } else {
                        self.daily_summary_exchange
                            .decrement_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections,
                            bacteria,
                        );
                    }
                }
            }
        }
    }

    /// Apply the complete production transition into hospital care.
    ///
    /// Both the daily admission route and treatment-triggered admission use
    /// this path. Marking care dirty is essential for OPAT admissions: those
    /// drugs do not block discharge, so no later blocking-drug transition
    /// would otherwise schedule the first eligible trial for the next day.
    fn admit_person_to_hospital(&mut self, person: usize, timestep: u64) -> bool {
        let output_tag = (
            self.v1_output_region(person),
            self.care_population.is_hospitalized(person),
        );
        if !self.care_population.admit(person, timestep) {
            return false;
        }
        if self.daily_summary.enabled() {
            self.schema6_classification_tags
                .entry(person)
                .or_insert(output_tag);
        }
        current_state::hospital_status_changed(
            &self.daily_summary_exchange,
            self.worker_id,
            self.v1_output_region(person),
            true,
        );
        self.set_person_infection_hospitalized(person, true);
        self.acquisition_population
            .set_hospitalized(person, true, &self.acquisition_envelopes);
        self.travel_population.update_hospitalized(person, true);
        self.update_mortality_context(person, timestep);
        self.mark_treatment_context_dirty(person);
        self.mark_care_dirty(person);
        true
    }

    /// Apply a selected drug's placement rule only after its course action succeeds.
    /// Selection, dose and course context must already be fixed from pre-admission state.
    fn apply_treatment_triggered_admission(
        &mut self,
        person: usize,
        drug: usize,
        timestep: u64,
        admission_draw: u64,
    ) -> bool {
        if !self.hospitalization || self.care_population.is_hospitalized(person) {
            return false;
        }
        #[cfg(test)]
        {
            self.treatment_admission_trials_for_test += 1;
        }
        if !self.treatment_program.requires_hospital_management(drug)
            && !self.treatment_program.opat_admission(drug, admission_draw)
        {
            return false;
        }
        let admitted = self.admit_person_to_hospital(person, timestep);
        if admitted {
            self.pathway_admission(person, timestep, true);
            if let Some(observer) = &mut self.journeys {
                observer.admitted(
                    person,
                    if self.treatment_program.requires_hospital_management(drug) {
                        journeys::Admission::HospitalDrug(drug)
                    } else {
                        journeys::Admission::Opat(drug)
                    },
                );
            }
        }
        admitted
    }

    fn progress_hospitalization(
        &mut self,
        timestep: u64,
        seed: u64,
    ) -> (HospitalAdmissionGenerationReport, u64, u64) {
        self.serious_illness.expire(timestep);
        let index = &self.person_infections;
        let infections = &self.infections;
        let sepsis_infections = &self.sepsis_infections_by_person;
        let blocking_drugs = &self.discharge_blocking_drugs_by_person;
        let care_program = Arc::clone(&self.care_program);
        self.care_population.initialize_timeline(
            timestep,
            seed ^ 0x6A09_E667_F3BC_C909,
            &care_program,
            |person| {
                care_program.discharge_allowed(
                    regimen::needs_inpatient_care(index, infections, person),
                    sepsis_infections[person],
                    blocking_drugs[person],
                )
            },
        );

        let mut admission_events = std::mem::take(&mut self.hospital_admission_events);
        let report = self.care_population.generate_admissions(
            &care_program,
            timestep,
            self.age_delta_at(timestep),
            &self.age_days_at_anchor_by_person,
            seed ^ 0xBB67_AE85_84CA_A73B,
            &mut admission_events,
        );
        let next_day = timestep.saturating_add(1).min(u32::MAX as u64) as u32;
        let mut checksum = 0x510E_527F_ADE6_82D1u64;
        for event in admission_events.iter().copied() {
            let person = event.person as usize;
            if !self.admit_person_to_hospital(person, timestep) {
                continue;
            }
            self.pathway_admission(person, timestep, false);
            if let Some(observer) = &mut self.journeys {
                observer.admitted(person, journeys::Admission::Ordinary);
            }
            // Only ordinary admissions can reveal a new illness. Placement
            // for treatment alone bypasses this path and preserves any window.
            if event.serious_illness {
                self.serious_illness.start(
                    event.person,
                    timestep,
                    care_program.serious_illness_duration_days,
                );
            }
            let eligible = care_program.discharge_allowed(
                regimen::needs_inpatient_care(&self.person_infections, &self.infections, person),
                self.sepsis_infections_by_person[person],
                self.discharge_blocking_drugs_by_person[person],
            );
            self.care_population.set_discharge_eligibility(
                person,
                eligible,
                next_day,
                seed ^ 0x3C6E_F372_FE94_F82B,
                &care_program,
            );
            checksum = checksum.rotate_left(9)
                ^ ((self.global_start + person) as u64)
                ^ timestep.rotate_left((person % 63) as u32);
        }
        self.hospital_admission_events = admission_events;

        let mut due = std::mem::take(&mut self.hospital_discharge_scratch);
        self.care_population.take_due_discharges(timestep, &mut due);
        let mut discharges = 0u64;
        for person_u32 in due.iter().copied() {
            let person = person_u32 as usize;
            let output_tag = (
                self.v1_output_region(person),
                self.care_population.is_hospitalized(person),
            );
            if !self
                .care_population
                .discharge(person, self.age_days_at_anchor_by_person[person])
            {
                continue;
            }
            self.cdi.discharge(person);
            if self.daily_summary.enabled() {
                self.schema6_classification_tags
                    .entry(person)
                    .or_insert(output_tag);
            }
            current_state::hospital_status_changed(
                &self.daily_summary_exchange,
                self.worker_id,
                self.v1_output_region(person),
                false,
            );
            self.set_person_infection_hospitalized(person, false);
            self.acquisition_population.set_hospitalized(
                person,
                false,
                &self.acquisition_envelopes,
            );
            self.travel_population.update_hospitalized(person, false);
            self.update_mortality_context(person, timestep);
            mark_person_once(
                person,
                &mut self.treatment_context_dirty_by_person,
                &mut self.treatment_context_dirty_people,
            );
            discharges += 1;
            checksum = checksum.rotate_right(7)
                ^ ((self.global_start + person) as u64).rotate_left(31)
                ^ timestep;
        }
        self.hospital_discharge_scratch = due;
        (report, discharges, checksum)
    }

    fn synchronize_care_contexts(&mut self, timestep: u64, seed: u64) {
        let dirty_people = std::mem::take(&mut self.care_dirty_people);
        let first_trial_day = timestep.saturating_add(1).min(u32::MAX as u64) as u32;
        for person_u32 in dirty_people.iter().copied() {
            let person = person_u32 as usize;
            self.care_dirty_by_person[person] = 0;
            if self.alive_by_person[person] == 0 {
                continue;
            }
            self.care_population.update_context(
                person,
                CareAdmissionContext {
                    region_living: self.region_living_by_person[person],
                    has_sepsis: self.sepsis_infections_by_person[person] != 0,
                    has_severe_symptomatic_infection: self.severe_symptomatic_infections_by_person
                        [person]
                        != 0,
                    // The downward crossing already removes serious resistance from this
                    // count. Checking for physical occupancy again would be redundant.
                    has_serious_resistance: self.serious_resistance_infections_by_person[person]
                        != 0,
                },
                self.age_days_at_anchor_by_person[person],
            );
            if self.care_population.is_hospitalized(person) {
                let eligible = self.care_program.discharge_allowed(
                    regimen::needs_inpatient_care(
                        &self.person_infections,
                        &self.infections,
                        person,
                    ),
                    self.sepsis_infections_by_person[person],
                    self.discharge_blocking_drugs_by_person[person],
                );
                self.care_population.set_discharge_eligibility(
                    person,
                    eligible,
                    first_trial_day,
                    seed ^ 0xA54F_F53A_5F1D_36F1,
                    &self.care_program,
                );
            }
        }
        self.care_dirty_people = dirty_people;
        self.care_dirty_people.clear();
    }

    #[inline]
    fn mark_care_dirty(&mut self, person: usize) {
        if self.hospitalization {
            mark_person_once(
                person,
                &mut self.care_dirty_by_person,
                &mut self.care_dirty_people,
            );
        }
    }

    #[inline]
    fn mark_treatment_context_dirty(&mut self, person: usize) {
        mark_person_once(
            person,
            &mut self.treatment_context_dirty_by_person,
            &mut self.treatment_context_dirty_people,
        );
    }

    fn update_mortality_context(&mut self, person: usize, timestep: u64) {
        let context = BackgroundMortalityContext {
            region: self.region_living_by_person[person],
            male: self.male_by_person[person] != 0,
            immunodeficient: self.immunodeficient_by_person[person] != 0,
            hospitalized: self.care_population.is_hospitalized(person),
        };
        let age = age_at_delta(
            self.age_days_at_anchor_by_person[person],
            self.age_delta_at(timestep),
        );
        self.mortality_population
            .update_context(person, context, age);
    }

    #[inline]
    fn active_syndromes_for_person(&self, person: usize) -> ActiveSyndromeSet {
        let mut accumulator = ActiveSyndromeAccumulator::default();
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            let infection = &self.infections[bacteria];
            infection.observe_presentation(record, bacteria, &mut accumulator);
        }
        accumulator.finish()
    }

    // Derived from the clinical presentation, never the unidentified
    // organism. Keep invasive sites and the bone/joint planning pathway
    // outside the ordinary community adjustment.
    fn nonsevere_community(
        &self,
        person: usize,
        sites: ActiveSyndromeSet,
        mut identified: u64,
    ) -> bool {
        if sites.is_empty()
            || self.care_population.is_hospitalized(person)
            || self.sepsis_infections_by_person[person] != 0
            || self.severe_symptomatic_infections_by_person[person] != 0
            || [4, 5, 6, 9].into_iter().any(|site| sites.contains(site))
        {
            return false;
        }
        while identified != 0 {
            let b = identified.trailing_zeros() as usize;
            identified &= identified - 1;
            if b == cdi::CDI || sti::kind(b).is_some() {
                return false;
            }
        }
        true
    }

    fn treatment_initiation_context(&self, person: usize) -> TreatmentInitiationContext {
        // A retained result in a recovered episode is history, not an
        // indication to direct treatment of a different episode.
        let active_syndromes = self.active_syndromes_for_person(person);
        let mut identified = 0u64;
        if self.identified_infections_by_person[person] != 0 {
            for reference in self.person_infections.records_for_person(person) {
                let infection = &self.infections[reference.bacteria as usize];
                let i = reference.record as usize;
                if infection.diagnostic_slot[i] != NO_DIAGNOSTIC_SLOT
                    && infection.current_indication(i)
                {
                    identified |= 1u64 << reference.bacteria;
                }
            }
        }
        TreatmentInitiationContext {
            region_living: self.region_living_by_person[person],
            availability_region: treatment_availability_region(
                self.travel_population.current_region(person),
                self.region_living_by_person[person],
            ),
            symptomatic_infection_present: !active_syndromes.is_empty(),
            nonsevere_community: self.nonsevere_community(person, active_syndromes, identified),
            has_identified_symptomatic_infection: identified != 0,
            has_sepsis: self.sepsis_infections_by_person[person] != 0,
            hospitalized: self.care_population.is_hospitalized(person),
            immunodeficient: self.immunodeficient_by_person[person] != 0,
            current_drug_count: self.treatments.ordinary_mask(person).count_ones() as u8,
            dominant_syndrome_class: self
                .treatment_program
                .dominant_syndrome_class(active_syndromes),
        }
    }

    fn synchronize_treatment_contexts(&mut self) {
        let dirty = std::mem::take(&mut self.treatment_context_dirty_people);
        for person_u32 in dirty.iter().copied() {
            let person = person_u32 as usize;
            self.treatment_context_dirty_by_person[person] = 0;
            if self.alive_by_person[person] == 0 {
                continue;
            }
            let context = self.treatment_initiation_context(person);
            self.treatment_initiation_index
                .update_context(person, context);
        }
        self.treatment_context_dirty_people = dirty;
        self.treatment_context_dirty_people.clear();
    }

    fn primary_cessation_infection(
        &self,
        person: usize,
        drug: usize,
        _timestep: u64,
    ) -> Option<(usize, usize)> {
        // For concurrent indications the lowest daily stopping probability
        // governs the shared drug. Neither hidden species nor true potency
        // select the duration of an unidentified empirical course.
        self.person_infections
            .records_for_person(person)
            .filter_map(|r| {
                let b = r.bacteria as usize;
                let i = r.record as usize;
                let inf = &self.infections[b];
                (inf.course[i].treatment_drugs & (1u64 << drug) != 0 && inf.ill(i))
                    .then_some((b, i))
            })
            .min_by(|&a, &b| {
                self.stop_probability(person, a)
                    .total_cmp(&self.stop_probability(person, b))
                    .then(a.cmp(&b))
            })
    }

    fn stop_probability(&self, person: usize, (b, i): (usize, usize)) -> f64 {
        let inf = &self.infections[b];
        let identified = (inf.diagnostic_slot[i] != NO_DIAGNOSTIC_SLOT).then_some(b);
        let syndrome = if inf.course[i].bloodstream_involvement_known {
            course::BLOOD
        } else {
            inf.syndrome[i]
        };
        self.treatment_program.infection_cessation_probability(
            identified,
            self.travel_population.current_region(person) as usize,
            syndrome as usize,
        )
    }

    fn progress_treatment_cessation(&mut self, timestep: u64, seed: u64) -> (u64, u64, u64) {
        let late_stops = self.review_recovered_ast(timestep, seed);
        self.treatment_active_scratch.clear();
        self.treatment_active_scratch.extend(
            self.treatments
                .active_records()
                .filter(|exposure| exposure.is_current()),
        );
        let mut evaluations = 0u64;
        let mut stops = late_stops;
        let mut checksum = 0x5BE0_CD19_137E_2179u64;
        for scratch_idx in 0..self.treatment_active_scratch.len() {
            let exposure = self.treatment_active_scratch[scratch_idx];
            let person = exposure.person as usize;
            let drug = exposure.drug as usize;
            if self.treatments.ordinary_mask(person) & (1u64 << drug) == 0 {
                continue;
            }
            if self.reconsider_existing(person, drug) {
                stops += 1;
                continue;
            }
            if self.planned_courses.holds(person, drug)
                || u64::from(exposure.last_start_day).saturating_add(1) == timestep
            {
                continue;
            }

            let primary_infection = self.primary_cessation_infection(person, drug, timestep);
            let probability = primary_infection.map_or_else(
                || self.treatment_program.no_infection_cessation_probability(),
                |indication| self.stop_probability(person, indication),
            );
            if probability <= 0.0 {
                continue;
            }
            evaluations += 1;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ ((self.global_start + person) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (drug as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ u64::from(primary_infection.is_some()).rotate_left(47)
                    ^ 0x1F83_D9AB_FB41_BD6B,
            );
            checksum = checksum.rotate_left(7)
                ^ probability.to_bits()
                ^ draw.rotate_left((drug % 63) as u32);
            if unit_f64(draw) >= probability {
                continue;
            }
            if self.treatments.stop(person, drug).is_none() {
                continue;
            }
            self.current_state_drug_stopped(person, drug);
            self.observe_link_end(
                person,
                drug,
                if primary_infection.is_some() {
                    "routine_ill"
                } else {
                    "routine_no_active_indication"
                },
            );
            self.record_persistent_infections_after_drug_stop(person, drug, timestep);
            stops += 1;
            mark_person_once(
                person,
                &mut self.treatment_context_dirty_by_person,
                &mut self.treatment_context_dirty_people,
            );
            let blocking = u8::from(self.treatments.active_records_for_person(person).any(
                |active| {
                    active.is_current()
                        && self.treatments.ordinary_mask(person) & (1u64 << active.drug) != 0
                        && self
                            .care_program
                            .discharge_blocking_drug(active.drug as usize)
                },
            ));
            if blocking != self.discharge_blocking_drugs_by_person[person] {
                self.discharge_blocking_drugs_by_person[person] = blocking;
                if self.hospitalization {
                    mark_person_once(
                        person,
                        &mut self.care_dirty_by_person,
                        &mut self.care_dirty_people,
                    );
                }
            }
        }
        (evaluations, stops, checksum)
    }

    fn record_persistent_infections_after_drug_stop(
        &mut self,
        person: usize,
        drug: usize,
        timestep: u64,
    ) {
        self.stopped_component(person, drug, timestep);
    }

    #[cfg(test)]
    fn treatment_selection_context(
        &self,
        person: usize,
        timestep: u64,
    ) -> TreatmentSelectionContext {
        self.selection_for_indications(person, timestep, u64::MAX)
    }

    fn selection_for_indications(
        &self,
        person: usize,
        timestep: u64,
        indications: u64,
    ) -> TreatmentSelectionContext {
        let mut identified_bacteria_mask = 0u64;
        let mut all_identified_ast_results_ready = true;
        let mut detected_resistance_drug_mask = 0u64;
        let mut recent_failure_bacteria_mask = 0u64;
        let mut active_syndrome_accumulator = ActiveSyndromeAccumulator::default();
        let mut severe_uti = false;
        // Keep failure history across episodes. Selection uses it only while the same
        // bacterium has a level strictly above `INFECTION_EPS` and the failure lies
        // within the configured window (rules:4103-4118, :4181-4197). A rebound or
        // reacquisition may make that history relevant again.
        let failure_memory_days = i64::from(self.treatment_program.drug_failure_memory_days());
        let mut link = self.treatment_failure_history.head_by_person[person];
        while link != NO_FAILURE_HISTORY_ENTRY {
            let idx = link as usize;
            link = self.treatment_failure_history.entry_next[idx];
            let bacteria = self.treatment_failure_history.entry_bacteria[idx] as usize;
            let failure_day = self.treatment_failure_history.entry_day[idx];
            if failure_day < 0 {
                continue;
            }
            let elapsed = timestep as i64 - i64::from(failure_day);
            if !(0..=failure_memory_days).contains(&elapsed) {
                continue;
            }
            let currently_active = self
                .person_infections
                .find_bacteria(person, bacteria)
                .is_some_and(|reference| {
                    let infection = &self.infections[bacteria];
                    let i = reference.record as usize;
                    infection.level[i] > INFECTION_EPS
                        && (infection.course_centre.is_none()
                            || !infection.course[i]
                                .residual(infection.level[i], infection.clinical_flags[i]))
                });
            if currently_active {
                recent_failure_bacteria_mask |= 1u64 << bacteria;
            }
        }
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            let infection = &self.infections[bacteria];
            infection.observe_presentation(record, bacteria, &mut active_syndrome_accumulator);
            severe_uti |= indications & (1u64 << bacteria) != 0
                && infection.syndrome[record] == 1
                && infection.clinical_flags[record] & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0;
            let diagnostic_slot = infection.diagnostic_slot[record];
            if indications & (1u64 << bacteria) == 0
                || diagnostic_slot == NO_DIAGNOSTIC_SLOT
                || !infection.current_indication(record)
            {
                continue;
            }
            identified_bacteria_mask |= 1u64 << bacteria;
            let result_profile = self.diagnostics.result_profile(diagnostic_slot);
            if !result_profile.is_valid() {
                all_identified_ast_results_ready = false;
                continue;
            }
            let profile = self.infection_genotypes.profile(bacteria, result_profile);
            let error_mask = self.diagnostics.result_error_mask(diagnostic_slot);
            for (drug, &resistance) in profile.iter().enumerate() {
                if self
                    .testing_program
                    .result_value(resistance, error_mask & (1u64 << drug) != 0)
                    > 0.0
                {
                    detected_resistance_drug_mask |= 1u64 << drug;
                }
            }
        }
        let active_syndromes = active_syndrome_accumulator.finish();
        recent_failure_bacteria_mask &= indications;
        let identified_ast_results_ready =
            identified_bacteria_mask != 0 && all_identified_ast_results_ready;
        let regional_surveillance_bacteria_mask = if identified_bacteria_mask != 0 {
            identified_bacteria_mask
        } else if active_syndromes.is_empty() && self.sepsis_infections_by_person[person] != 0 {
            self.syndrome_program
                .plausible_bacteria_mask(1 << (course::BLOOD - 1))
        } else {
            self.syndrome_program
                .plausible_bacteria_mask(active_syndromes.mask())
        };
        TreatmentSelectionContext {
            age_days: age_at_delta(
                self.age_days_at_anchor_by_person[person],
                self.age_delta_at(timestep),
            ),
            symptomatic_infection_present: !active_syndromes.is_empty(),
            severe_uti,
            nonsevere_community: self.nonsevere_community(
                person,
                active_syndromes,
                identified_bacteria_mask,
            ),
            has_sepsis: self.sepsis_infections_by_person[person] != 0,
            hospitalized: self.care_population.is_hospitalized(person),
            immunodeficient: self.immunodeficient_by_person[person] != 0,
            perceived_penicillin_allergy: self.perceived_penicillin_allergy_by_person[person] != 0,
            active_syndromes,
            identified_bacteria_mask,
            identified_ast_results_ready,
            regional_surveillance_bacteria_mask: self
                .acquisition_program
                .active_organisms(regional_surveillance_bacteria_mask),
            detected_resistance_drug_mask,
            recent_failure_bacteria_mask,
            any_recent_treatment_failure: recent_failure_bacteria_mask != 0,
            toxicity_avoid_drug_mask: self.treatments.toxicity_avoid_mask(person),
            selection_trigger: TreatmentSelectionTrigger::Routine,
            trigger_exclusion_mask: 0,
        }
    }

    fn course_context(
        &self,
        person: usize,
        context: TreatmentSelectionContext,
    ) -> TreatmentUseContext {
        if context.identified_bacteria_mask != 0 {
            TreatmentUseContext::Targeted
        } else if !context.has_sepsis
            && !context.symptomatic_infection_present
            && context.immunodeficient
        {
            TreatmentUseContext::Prophylaxis
        } else if context.symptomatic_infection_present || context.has_sepsis {
            TreatmentUseContext::Empiric
        } else if self.active_above_eps_infections_by_person[person] != 0 {
            TreatmentUseContext::OtherActiveAsymptomaticModelledInfection
        } else {
            TreatmentUseContext::OtherNoActiveModelledInfection
        }
    }

    fn progress_treatment_observation_actions_and_toxicity(
        &mut self,
        timestep: u64,
        seed: u64,
    ) -> (
        TreatmentTrackingReport,
        TreatmentInitiationReport,
        TreatmentToxicityReport,
    ) {
        self.treatments.advance_toxicity_avoidance(
            timestep,
            self.treatment_program
                .toxicity_discontinuation_avoidance_days(),
        );
        let tracking = self.progress_treatment_tracking(timestep, seed);
        self.synchronize_treatment_contexts();
        let initiation = self.progress_treatment_initiation(timestep, seed);
        self.initiate_external_treatments(timestep, seed);
        let toxicity = self.progress_toxicity(timestep);
        self.synchronize_treatment_contexts();
        (tracking, initiation, toxicity)
    }

    fn progress_treatment_initiation(
        &mut self,
        timestep: u64,
        seed: u64,
    ) -> (u64, u64, u64, u64, u64) {
        let available_drug_masks = self.treatment_program.available_drug_masks(timestep);
        let generation = self.treatment_initiation_index.generate_candidates(
            &self.treatment_program,
            timestep,
            seed ^ 0xA54F_F53A_5F1D_36F1,
            &available_drug_masks,
            &mut self.treatment_candidate_scratch,
        );
        let mut starts = 0u64;
        let mut checksum = 0xCBBB_9D5D_C105_9ED8u64;
        for candidate_idx in 0..self.treatment_candidate_scratch.len() {
            let person = self.treatment_candidate_scratch[candidate_idx] as usize;
            #[cfg(feature = "r8-05-formulary-telemetry")]
            let candidate_context = self.treatment_initiation_context(person);
            #[cfg(feature = "r8-05-formulary-telemetry")]
            let candidate_available_drugs = available_drug_masks
                [candidate_context.availability_region as usize]
                .count_ones() as usize;
            let Some(indications) = self.prescribing_indications(person, timestep, seed) else {
                continue;
            };
            if self.treatment_forced_action_by_person[person] != 0 {
                #[cfg(feature = "r8-05-formulary-telemetry")]
                record_formulary_forced_action_suppressed(candidate_available_drugs);
                continue;
            }
            #[cfg(feature = "r8-05-formulary-telemetry")]
            record_formulary_selection_reached(candidate_available_drugs);
            let context = self.selection_for_indications(person, timestep, indications);
            let choice_draw = splitmix64(
                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ ((self.global_start + person) as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ 0x4528_21E6_38D0_1377,
            );
            let region = self.travel_population.current_region(person) as usize;
            let availability_region = treatment_availability_region(
                self.travel_population.current_region(person),
                self.region_living_by_person[person],
            );
            let available_drug_mask = available_drug_masks[availability_region as usize];
            let hospitalized = self.care_population.is_hospitalized(person);
            let profile_exchange = &self.profile_exchange;
            let choice = self.treatment_program.choose_drug(
                self.empiric.causes(region, hospitalized),
                &self.program,
                context,
                timestep,
                available_drug_mask,
                availability_region,
                choice_draw,
                &mut self.treatment_score_scratch,
                &mut self.treatment_weight_scratch,
                |bacteria, drug| {
                    profile_exchange.resistance_prevalence(region, bacteria, hospitalized, drug)
                },
            );
            let Some(choice) = choice else {
                #[cfg(feature = "r8-05-formulary-telemetry")]
                record_formulary_no_viable_candidate(candidate_available_drugs);
                continue;
            };
            let drug = choice.drug as usize;
            #[cfg(test)]
            let drug = self.routine_drug_override_for_test.unwrap_or(drug);
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            let prior_current = self.treatments.has_current_drug(person, drug);
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            let prior_context = self
                .treatments
                .records_for_person(person)
                .find(|exposure| exposure.drug as usize == drug)
                .map(|exposure| exposure.context)
                .unwrap_or(TreatmentUseContext::None);
            checksum = checksum.rotate_left(11)
                ^ choice.score.to_bits()
                ^ ((self.global_start + person) as u64).rotate_left(23)
                ^ (drug as u64).rotate_left(41);

            let indications = if cdi::oral_choice(context.identified_bacteria_mask, drug) {
                indications & cdi::BIT
            } else {
                indications
            };
            // Continuing the same agent does not change the treatment clock,
            // dose, response draw, admission status or new-course counts.
            if self.treatments.ordinary_mask(person) & (1u64 << drug) != 0 {
                self.continue_route(
                    person,
                    drug,
                    timestep,
                    context.identified_bacteria_mask,
                    splitmix64(choice_draw ^ 0xBE54_66CF_34E9_0C6C),
                );
                self.register_course(person, indications, drug, timestep, context, false);
                self.link_prescription(person, indications, drug, choice_draw);
                #[cfg(test)]
                {
                    self.routine_start_outcome_for_test = Some(TreatmentStartOutcome::Refreshed);
                }
                continue;
            }
            if !context.has_sepsis {
                self.replace_indications(person, indications);
            }

            let level = self.treatment_program.initial_level_for_start(
                drug,
                context.identified_bacteria_mask != 0,
                splitmix64(choice_draw ^ 0x3C6E_F372_FE94_F82B),
            );
            let course_context = if self.treatments.context_tracking_enabled() {
                self.course_context(person, context)
            } else {
                TreatmentUseContext::None
            };
            let prior_mask = self.treatments.current_mask(person);
            let start_outcome = self.treatments.start_with_context(
                person,
                drug,
                timestep.min(u32::MAX as u64) as u32,
                level,
                course_context,
            );
            self.record_schema6_targeted_start(
                person,
                course_context,
                start_outcome,
                context.identified_bacteria_mask,
            );
            #[cfg(feature = "r8-05-formulary-telemetry")]
            record_formulary_course_action(candidate_available_drugs, start_outcome);
            #[cfg(feature = "r8-23-eligibility-telemetry")]
            record_uti_course_action(context, drug, start_outcome);
            #[cfg(feature = "prophylaxis-pool-telemetry")]
            {
                let stored_context_after = self
                    .treatments
                    .records_for_person(person)
                    .find(|exposure| exposure.drug as usize == drug)
                    .map(|exposure| exposure.context)
                    .unwrap_or(TreatmentUseContext::None);
                record_prophylaxis_course_action(
                    timestep,
                    context,
                    drug,
                    course_context,
                    start_outcome,
                    prior_current,
                    prior_context,
                    stored_context_after,
                );
            }
            #[cfg(test)]
            {
                self.routine_start_outcome_for_test = Some(start_outcome);
            }
            if start_outcome != TreatmentStartOutcome::Started {
                continue;
            }
            self.current_state_drug_started(person, drug, prior_mask);
            starts += 1;
            let single_outpatient =
                self.register_course(person, indications, drug, timestep, context, true);
            self.link_prescription(person, indications, drug, choice_draw);
            self.note_treatment_state_change(person);
            let admission_draw = splitmix64(choice_draw ^ 0xBE54_66CF_34E9_0C6C);
            if !single_outpatient
                && self
                    .treatment_program
                    .requires_parenteral_placement(drug, context.nonsevere_community)
                && self.apply_treatment_triggered_admission(person, drug, timestep, admission_draw)
            {
                self.observe_sti_admission(indications, timestep);
            }
        }
        (
            generation.strata_visited,
            generation.eligible_people,
            generation.candidates,
            starts,
            checksum,
        )
    }

    fn progress_toxicity(&mut self, timestep: u64) -> (u64, u64, u64, u64) {
        let disruption_decay = self.treatment_program.microbiome_disruption_decay_factor();
        let (toxicity_inputs, disruption_tier_moves) = {
            let treatments = &mut self.treatments;
            let acquisition = &mut self.acquisition_population;
            let disruption_inputs = &mut self.microbiome_disruption_input_by_person;
            let envelopes = &self.acquisition_envelopes;
            let toxicity_dirty = &mut self.toxicity_dirty_by_person;
            let toxicity_dirty_people = &mut self.toxicity_dirty_people;
            let toxicity_inputs = treatments.apply_toxicity_inputs(
                timestep,
                &self.treatment_program,
                |person, amount| {
                    disruption_inputs[person] += amount;
                },
                |person| mark_person_once(person, toxicity_dirty, toxicity_dirty_people),
            );
            let tier_moves = acquisition.advance_microbiome_disruption(
                disruption_decay,
                disruption_inputs,
                envelopes,
            );
            (toxicity_inputs, tier_moves)
        };

        let toxicity_dirty_people = std::mem::take(&mut self.toxicity_dirty_people);
        for &person_u32 in &toxicity_dirty_people {
            let person = person_u32 as usize;
            self.toxicity_dirty_by_person[person] = 0;
            let hazard =
                self.treatments
                    .toxicity_hazard_at(person, timestep, &self.treatment_program);
            if self.treatments.on_any_current_drug(person) {
                self.treatments
                    .snapshot_toxicity_hazard(person, timestep, hazard);
            }
            self.toxicity_mortality.observe_hazard(person, hazard);
        }
        self.toxicity_dirty_people = toxicity_dirty_people;
        self.toxicity_dirty_people.clear();

        let mut current_people = std::mem::take(&mut self.treatment_candidate_scratch);
        current_people.clear();
        current_people.extend_from_slice(self.treatments.current_people());
        let evaluations = current_people.len() as u64;
        let age_delta = self.age_delta_at(timestep);
        let threshold = self.treatment_program.toxicity_discontinuation_threshold();
        let mut stops = 0u64;
        let mut checksum = 0x428A_2F98_D728_AE22u64 ^ disruption_tier_moves.rotate_left(17);
        for person_u32 in current_people.iter().copied() {
            let person = person_u32 as usize;
            let hazard = self.treatments.toxicity_hazard_for_mortality(
                person,
                timestep,
                &self.treatment_program,
            );
            self.treatments
                .snapshot_toxicity_hazard(person, timestep, hazard);
            self.toxicity_mortality.observe_hazard(person, hazard);
            let risk = self.treatment_program.toxicity_death_risk(
                hazard,
                age_at_delta(self.age_days_at_anchor_by_person[person], age_delta),
                self.immunodeficient_by_person[person] != 0,
                self.care_population.is_hospitalized(person),
            );
            checksum = checksum.rotate_left(9)
                ^ hazard.to_bits()
                ^ risk.to_bits().rotate_left((person % 63) as u32);
            if threshold <= 0.0 || risk <= threshold {
                continue;
            }
            let Some((drug, reservoir)) =
                self.treatments
                    .worst_current_toxicity(person, timestep, &self.treatment_program)
            else {
                continue;
            };
            let external_masks = self.treatments.external_masks(person);
            if self
                .treatments
                .stop_for_toxicity(person, drug as usize, timestep, &self.treatment_program)
                .is_none()
            {
                continue;
            }
            for (k, mask) in external_masks.into_iter().enumerate() {
                if mask & (1u64 << drug) != 0 {
                    self.daily_summary
                        .add_external(external::TOXICITY_STOPS + k, 1);
                }
            }
            self.current_state_drug_stopped(person, drug as usize);
            stops += 1;
            checksum ^= reservoir
                .to_bits()
                .rotate_right((drug as usize % 63) as u32);
            self.observe_link_end(person, drug as usize, "toxicity");
            self.record_persistent_infections_after_drug_stop(person, drug as usize, timestep);
            self.mark_treatment_context_dirty(person);
            let blocking = u8::from(self.treatments.active_records_for_person(person).any(
                |active| {
                    active.is_current()
                        && self.treatments.ordinary_mask(person) & (1u64 << active.drug) != 0
                        && self
                            .care_program
                            .discharge_blocking_drug(active.drug as usize)
                },
            ));
            if blocking != self.discharge_blocking_drugs_by_person[person] {
                self.discharge_blocking_drugs_by_person[person] = blocking;
                self.mark_care_dirty(person);
            }
        }
        self.treatment_candidate_scratch = current_people;
        (toxicity_inputs, evaluations, stops, checksum)
    }

    fn record_mortality_population(&mut self) {
        // Live location, including treatment admissions today. Count people
        // once, even with multiple active organisms, before any deaths.
        let inpatients = self.care_population.hospitalized_people();
        let infected = inpatients
            .iter()
            .filter(|&&person| self.active_above_eps_infections_by_person[person as usize] != 0)
            .count() as u64;
        let serious = self
            .serious_illness
            .people()
            .filter(|&person| self.care_population.is_hospitalized(person as usize))
            .count() as u64;
        self.daily_summary.set_scalar(
            DailyScalar::InHospitalBeforeMortality,
            inpatients.len() as u64,
        );
        self.daily_summary
            .set_scalar(DailyScalar::InHospitalWithActiveInfection, infected);
        self.daily_summary.set_scalar(
            DailyScalar::WithSeriousUnderlyingIllness,
            self.serious_illness.len() as u64,
        );
        self.daily_summary
            .set_scalar(DailyScalar::InHospitalWithSeriousUnderlyingIllness, serious);
    }

    fn progress_mortality(&mut self, timestep: u64, seed: u64) -> MortalityProgressReport {
        if self.daily_summary.enabled() {
            self.record_mortality_population();
        }
        let mut report = MortalityProgressReport {
            checksum: 0xCBBB_9D5D_C105_9ED8,
            ..MortalityProgressReport::default()
        };
        let age_delta = self.age_delta_at(timestep);

        for position in 0..self.acute_mortality.touched_people().len() {
            let person = self.acute_mortality.touched_people()[position] as usize;
            if self.alive_by_person[person] == 0 {
                continue;
            }
            report.acute_people += 1;
            if !self.acute_mortality.has_sepsis(person) {
                continue;
            }
            let probability = self.mortality_program.sepsis_probability(
                age_at_delta(self.age_days_at_anchor_by_person[person], age_delta),
                self.region_living_by_person[person] as usize,
                self.immunodeficient_by_person[person] != 0,
                self.sepsis_support_today(person),
                self.acute_mortality.max_septic_level(person),
                self.acute_mortality.max_sepsis_duration(person),
                self.acute_mortality.max_sepsis_bacteria_override(person),
            );
            let global_person = self.global_start + person;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
                    ^ (global_person as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
                    ^ 0xB547_0917_9216_D5D9,
            );
            report.checksum = report.checksum.rotate_left(7)
                ^ probability.to_bits()
                ^ (global_person as u64).rotate_left(19);
            if probability > 0.0 && unit_f64(draw) < probability {
                self.mark_mortality_death(person, DEATH_CAUSE_SEPSIS, &mut report);
            }
        }

        let maximum_vulnerability = self
            .treatment_program
            .maximum_toxicity_vulnerability_multiplier();
        let mut candidates = std::mem::take(&mut self.mortality_candidate_scratch);
        report.toxicity_groups = self.toxicity_mortality.generate_envelope_candidates(
            timestep,
            seed ^ 0x9216_D5D9_8979_FB1B,
            maximum_vulnerability,
            &mut candidates,
        );
        report.toxicity_candidates = candidates.len() as u64;
        for &person_u32 in &candidates {
            let person = person_u32 as usize;
            if self.alive_by_person[person] == 0
                || self.death_cause_by_person[person] != DEATH_CAUSE_NONE
            {
                continue;
            }
            let envelope = self
                .toxicity_mortality
                .envelope_probability(person, maximum_vulnerability);
            let hazard = self.treatments.toxicity_hazard_for_mortality(
                person,
                timestep,
                &self.treatment_program,
            );
            self.toxicity_mortality.retier_exact(person, hazard);
            let probability = self.treatment_program.toxicity_death_risk(
                hazard,
                age_at_delta(self.age_days_at_anchor_by_person[person], age_delta),
                self.immunodeficient_by_person[person] != 0,
                self.care_population.is_hospitalized(person),
            );
            debug_assert!(probability <= envelope + 32.0 * f64::EPSILON);
            let global_person = self.global_start + person;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0xC13F_A9A9_02A6_328F)
                    ^ (global_person as u64).wrapping_mul(0x91E1_0DA5_C79E_7B1D)
                    ^ 0xD5A7_9164_79E8_0B2D,
            );
            report.checksum = report.checksum.rotate_left(11)
                ^ probability.to_bits()
                ^ hazard.to_bits().rotate_right(17);
            if envelope > 0.0
                && probability > 0.0
                && unit_f64(draw) < (probability / envelope).clamp(0.0, 1.0)
            {
                self.mark_mortality_death(person, DEATH_CAUSE_DRUG_TOXICITY, &mut report);
            }
        }

        for position in 0..self.acute_mortality.touched_people().len() {
            let person = self.acute_mortality.touched_people()[position] as usize;
            if self.alive_by_person[person] == 0
                || self.death_cause_by_person[person] != DEATH_CAUSE_NONE
            {
                continue;
            }
            let probability = self.acute_mortality.infection_non_sepsis_risk(person);
            if probability <= 0.0 {
                continue;
            }
            let global_person = self.global_start + person;
            let draw = splitmix64(
                seed ^ timestep.wrapping_mul(0xDB4F_0B91_75AE_2165)
                    ^ (global_person as u64).wrapping_mul(0xBBE0_5633_03A4_61A5)
                    ^ 0x9272_2C85_1F25_6723,
            );
            report.checksum = report.checksum.rotate_left(13)
                ^ probability.to_bits()
                ^ (global_person as u64).rotate_right(23);
            if unit_f64(draw) < probability {
                self.mark_mortality_death(person, DEATH_CAUSE_INFECTION_NON_SEPSIS, &mut report);
            }
        }

        let background = self.mortality_population.generate_background_candidates(
            &self.mortality_program,
            timestep,
            seed ^ 0xD131_0BA6_98DF_B5AC,
            &mut candidates,
        );
        report.background_groups = background.groups_visited;
        report.background_envelope_candidates = background.envelope_candidates;
        report.age_transitions = background.age_transitions;
        for &person_u32 in &candidates {
            let person = person_u32 as usize;
            if self.alive_by_person[person] != 0
                && self.death_cause_by_person[person] == DEATH_CAUSE_NONE
            {
                self.mark_mortality_death(person, DEATH_CAUSE_BACKGROUND, &mut report);
            }
        }
        // Independent of the ordinary hazard. mark_mortality_death retains
        // the first recorded cause, including any ordinary background death.
        self.serious_illness.death_candidates(
            splitmix64(
                seed ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (self.global_start as u64).rotate_left(23)
                    ^ 0xCE65_05A3_5FA3_2781,
            ),
            self.mortality_program
                .serious_illness_excess_death_probability,
            &mut candidates,
        );
        for &person in &candidates {
            if self.alive_by_person[person as usize] != 0
                && self.death_cause_by_person[person as usize] == DEATH_CAUSE_NONE
            {
                self.daily_summary.add_external(external::SERIOUS_EXCESS, 1);
            }
            self.mark_mortality_death(person as usize, DEATH_CAUSE_BACKGROUND, &mut report);
        }
        self.mortality_candidate_scratch = candidates;

        let deaths = std::mem::take(&mut self.mortality_death_scratch);
        for &person_u32 in &deaths {
            let person = person_u32 as usize;
            let cause = self.death_cause_by_person[person];
            self.kill_person(person, timestep, cause);
        }
        self.mortality_death_scratch = deaths;
        self.mortality_death_scratch.clear();
        report
    }

    fn mark_mortality_death(
        &mut self,
        person: usize,
        cause: u8,
        report: &mut MortalityProgressReport,
    ) {
        debug_assert_ne!(cause, DEATH_CAUSE_NONE);
        if self.alive_by_person[person] == 0
            || self.death_cause_by_person[person] != DEATH_CAUSE_NONE
        {
            return;
        }
        self.death_cause_by_person[person] = cause;
        self.mortality_death_scratch.push(person as u32);
        report.deaths_total += 1;
        match cause {
            DEATH_CAUSE_BACKGROUND => report.deaths_background += 1,
            DEATH_CAUSE_SEPSIS => report.deaths_sepsis += 1,
            DEATH_CAUSE_INFECTION_NON_SEPSIS => report.deaths_infection_non_sepsis += 1,
            DEATH_CAUSE_DRUG_TOXICITY => report.deaths_drug_toxicity += 1,
            _ => unreachable!("unknown v3 death cause"),
        }
        report.checksum = report.checksum.rotate_left(17)
            ^ ((self.global_start + person) as u64)
            ^ u64::from(cause).rotate_left(41);
    }

    fn kill_person(&mut self, person: usize, timestep: u64, cause: u8) {
        debug_assert_eq!(self.alive_by_person[person], 1);
        debug_assert_ne!(cause, DEATH_CAUSE_NONE);
        // Death precedes today's infection/testing progression. Observe the
        // exact pre-removal diagnostic state, then close every output-only
        // episode while the infection and treatment records are still live.
        self.observe_clinical_death_day(person, timestep);
        let live_region = self.v1_output_region(person);
        let regional_region = self.schema6_classification_tag(person).0;
        let regional_age = age_at_delta(
            self.age_days_at_anchor_by_person[person],
            self.age_delta_at(timestep),
        );
        let regional_hospitalized = self.care_population.is_hospitalized(person);
        if self.daily_summary.enabled() {
            if cause == DEATH_CAUSE_DRUG_TOXICITY {
                for (k, mask) in self
                    .treatments
                    .external_masks(person)
                    .into_iter()
                    .enumerate()
                {
                    if mask != 0 {
                        self.daily_summary
                            .add_external(external::TOXICITY_DEATHS + k, 1);
                    }
                }
            }
            if self.serious_illness.contains(person as u32) {
                self.daily_summary
                    .add_scalar(DailyScalar::DeathsWithSeriousUnderlyingIllness, 1);
            }
            if regional_hospitalized {
                match cause {
                    DEATH_CAUSE_BACKGROUND => {
                        self.daily_summary
                            .add_scalar(DailyScalar::DeathsBackgroundInHospital, 1);
                        if self.active_above_eps_infections_by_person[person] != 0 {
                            self.daily_summary.add_scalar(
                                DailyScalar::DeathsBackgroundInHospitalWithActiveInfection,
                                1,
                            );
                        }
                    }
                    DEATH_CAUSE_SEPSIS | DEATH_CAUSE_INFECTION_NON_SEPSIS => {
                        self.daily_summary
                            .add_scalar(DailyScalar::DeathsInfectionInHospital, 1);
                    }
                    _ => {}
                }
            }
            let living_region = usize::from(self.v1_living_output_region(person));
            let regional_region = usize::from(regional_region);
            let contextual_cause = contextual_death_cause(cause);
            let regional_age_group = current_state::v1_output_age_group(regional_age);
            let counts_by_bacteria = death_cause_counts_by_bacteria(cause);
            let age_split_field = counts_by_bacteria
                .then(|| death_age_split_field(regional_age))
                .flatten();
            let model_scope_scalar = match cause {
                DEATH_CAUSE_SEPSIS => Some(DailyScalar::DeathsSepsisModelScope),
                DEATH_CAUSE_INFECTION_NON_SEPSIS => {
                    Some(DailyScalar::DeathsInfectionNonSepsisModelScope)
                }
                _ => None,
            };
            let scoped_death_cause = match cause {
                DEATH_CAUSE_SEPSIS => Some(0),
                DEATH_CAUSE_INFECTION_NON_SEPSIS => Some(1),
                _ => None,
            };
            let infection_non_sepsis_minimum_level =
                self.mortality_program.infection_non_sepsis_minimum_level();
            let mut has_model_scope_contributor = false;
            for reference in self.person_infections.records_for_person(person) {
                let bacteria = reference.bacteria as usize;
                let record = reference.record as usize;
                let infection = &self.infections[bacteria];
                let level = infection.level[record];
                if sti::in_window(timestep) && infection.syndrome[record] == bone::SITE {
                    self.joints.death(
                        (person, bacteria, infection.stream[record]),
                        regional_hospitalized,
                        infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0,
                    );
                }
                if sti::in_window(timestep) && level > INFECTION_EPS {
                    if let Some(k) = sti::kind(bacteria) {
                        let counts = &mut self.sti_summary.0[k];
                        counts[7] += 1;
                        counts[8] +=
                            u64::from(self.active_above_eps_infections_by_person[person] > 1);
                        counts[16
                            + match cause {
                                DEATH_CAUSE_BACKGROUND => 0,
                                DEATH_CAUSE_SEPSIS => 1,
                                DEATH_CAUSE_INFECTION_NON_SEPSIS => 2,
                                _ => 3,
                            }] += 1;
                        counts[30] += u64::from(regional_age < 15 * 365);
                        counts[31] += u64::from(
                            infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0,
                        );
                    }
                }
                let septic = infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0;
                let syndrome_id = usize::from(infection.syndrome[record]);
                // The v1 Full output attributes death to a bacterium only above
                // `INFECTION_EPS` (simulation.rs:5192-5210). A lingering record carries
                // no infection-death attribution.
                if level > INFECTION_EPS {
                    // S57 is intentionally all-cause and uses living/home
                    // region rather than effective current region.
                    self.daily_summary
                        .add_bacteria_region_death(bacteria, living_region, 1);
                    if counts_by_bacteria {
                        self.daily_summary
                            .add_bacteria(DailyBacteriaCount::Deaths, bacteria, 1);
                        if let Some(field) = age_split_field {
                            self.daily_summary.add_bacteria(field, bacteria, 1);
                        }
                        let acquisition_field = if infection.clinical_flags[record]
                            & INFECTION_HOSPITAL_ACQUIRED
                            != 0
                        {
                            DailyBacteriaCount::DeathsHospitalAcquired
                        } else {
                            DailyBacteriaCount::DeathsCommunityAcquired
                        };
                        self.daily_summary
                            .add_bacteria(acquisition_field, bacteria, 1);
                    }
                }
                if let Some(syndrome_cause) =
                    contextual_death_syndrome_cause(cause, level, septic, syndrome_id)
                {
                    self.daily_summary.add_syndrome_region_death(
                        syndrome_cause,
                        syndrome_id,
                        regional_region,
                        1,
                    );
                }
                if model_scope_scalar.is_some()
                    && !has_model_scope_contributor
                    && death_model_scope_record_qualifies(
                        cause,
                        level,
                        septic,
                        self.program.included_in_death_model_scope(bacteria),
                        infection_non_sepsis_minimum_level,
                    )
                {
                    has_model_scope_contributor = true;
                }
            }
            if model_scope_scalar.is_none() || has_model_scope_contributor {
                self.daily_summary
                    .add_region_cause_death(regional_region, contextual_cause, 1);
                self.daily_summary.add_region_age_cause_death(
                    regional_region,
                    regional_age_group,
                    contextual_cause,
                    1,
                );
            }
            if let Some(field) = model_scope_scalar {
                if has_model_scope_contributor {
                    self.daily_summary.add_scalar(field, 1);
                    self.regional_resistance_exchange.record_scoped_death(
                        self.worker_id,
                        regional_region,
                        regional_age_group,
                        scoped_death_cause.expect("model-scope death cause is classified"),
                    );
                }
            }
        }
        // Death uses the same retirement path as physical clearance and steady-state
        // replacement. Retire all records before removing the person so each
        // classification still sees the current care location.
        while let Some(reference) = self.person_infections.first_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let inf = &self.infections[bacteria];
            if let Some(observer) = &mut self.journeys {
                observer.observe(
                    bacteria,
                    inf,
                    reference.record as usize,
                    &self.diagnostics,
                    &self.infection_genotypes,
                    &self.testing_program,
                    &self.treatments,
                    self.care_population.is_hospitalized(person),
                    self.immunodeficient_by_person[person] != 0,
                    None,
                    Some(journeys::death(cause)),
                );
            }
            if inf.course_centre.is_some() {
                let i = reference.record as usize;
                let site = inf.syndrome[i] as usize;
                let septic = inf.clinical_flags[i] & INFECTION_CLINICAL_SEPSIS != 0;
                if inf.course[i].observed.entry != pathways::Entry::Outside {
                    self.pathway_summary.finish(
                        bacteria,
                        inf.syndrome[i],
                        &inf.course[i],
                        pathways::End::Death(cause),
                    );
                }
                let stats = &mut self.course_by_syndrome[site];
                stats.sepsis_ended_death += u64::from(septic);
                if contextual_death_syndrome_cause(cause, inf.level[i], septic, site).is_some() {
                    stats.infection_associated_deaths += 1;
                } else {
                    stats.competing_deaths += 1;
                }
            }
            let retired = self.remove_infection_record(bacteria, reference.record as usize, true);
            debug_assert_eq!(retired.person, person);
            adjust_infection_context_stocks(
                &self.daily_summary_exchange,
                self.worker_id,
                bacteria,
                retired.context_class,
                false,
            );
            if let Some(index) = self.hgt_donor_index.as_mut() {
                index.transition_infection(
                    person,
                    bacteria,
                    retired.any_mask,
                    0,
                    retired.microbiome_mask,
                );
            }
            decrement_u8(&mut self.active_infections_by_person[person]);
            if retired.context_class.above_eps {
                decrement_u8(&mut self.active_above_eps_infections_by_person[person]);
                // Remove S60/S69/B13 memberships before suspension clears the current
                // treatment mask.
                self.current_state_infection_deactivated(
                    person,
                    bacteria,
                    retired.syndrome,
                    retired.stored_positive,
                );
            }
            self.acquisition_population
                .set_infected(bacteria, person, false);
        }
        current_state::remove_person_regional_demography(
            &self.daily_summary_exchange,
            self.worker_id,
            live_region,
            regional_age,
            regional_hospitalized,
        );
        self.alive_by_person[person] = 0;
        self.alive_people -= 1;
        if self.immunodeficient_by_person[person] != IMMUNODEFICIENCY_NONE {
            self.immunodeficient_people -= 1;
        }
        self.treatment_failure_history.clear_person(person);
        if self.active_clinical_infections_by_person[person] != 0 {
            self.active_clinical_infections_by_person[person] = 0;
            self.clinically_infected_people -= 1;
        }
        self.death_day_by_person[person] = timestep.min(u32::MAX as u64) as u32;
        self.mortality_population.remove_person(person);
        self.serious_illness.remove_person(person as u32);
        self.recent_sepsis_recoveries.remove(&person);
        self.cdi.death(person as u32);
        self.toxicity_mortality.remove_person(person);
        self.age_transition_scheduler.remove_person(person);
        self.immunodeficiency_scheduler.remove_person(person);
        self.travel_population.remove_person(person);
        self.treatment_initiation_index.remove_person(person);
        // The infection records have retired, leaving only S58 per-drug memberships to
        // remove at death. Use the pre-suspension mask because the store retains residual
        // bits after suspension.
        let suspended_mask = self.treatments.current_mask(person);
        let mut ended = suspended_mask;
        while ended != 0 {
            if let Some(observer) = self.journeys.as_mut() {
                observer.end_course(person, ended.trailing_zeros() as usize);
            }
            self.planned_courses.close(
                person,
                ended.trailing_zeros() as usize,
                &mut self.sti_summary,
            );
            ended &= ended - 1;
        }
        self.treatments.suspend_person(person);
        current_state::treatment_mask_cleared(
            &self.daily_summary_exchange,
            &self.current_state,
            self.worker_id,
            person,
            suspended_mask,
            live_region,
            self.program.drug_count(),
            std::iter::empty(),
        );
        self.care_population.remove_person(person);
        self.acquisition_population
            .set_alive(person, false, &self.acquisition_envelopes);
        self.discharge_blocking_drugs_by_person[person] = 0;

        while let Some(bacteria) = self.microbiomes.first_bacteria(person) {
            let mask = if self.hgt_donor_index.is_some() {
                self.microbiomes.mask(person, bacteria)
            } else {
                0
            };
            let profile = self.microbiomes.remove(person, bacteria);
            if let Some(index) = self.hgt_donor_index.as_mut() {
                index.transition_microbiome(person, bacteria, mask, 0, false);
            }
            self.microbiome_genotypes
                .deactivate(&self.program, bacteria, profile);
            self.acquisition_population
                .set_microbiome(bacteria, person, false);
        }

        debug_assert_eq!(self.active_infections_by_person[person], 0);
    }

    fn progress_treatment_tracking(
        &mut self,
        timestep: u64,
        seed: u64,
    ) -> (u64, u64, u64, u64, u64, u64, u64) {
        let mut tracking_updates = 0u64;
        let mut failure_assessments = 0u64;
        let mut failures = 0u64;
        let mut switches = 0u64;
        let mut no_second_line = 0u64;
        let mut restarts = 0u64;
        let mut checksum = 0x7137_4491_23EF_65CDu64;
        let failure_enabled = self.treatment_program.treatment_failure_enabled();
        let base_response = self.program.drug_activity_to_bacteria_level_multiplier();
        let mut failure_events = std::mem::take(&mut self.treatment_failure_scratch);
        failure_events.clear();
        self.treatment_forced_action_by_person.fill(0);

        for bacteria in 0..self.infections.len() {
            {
                let infection = &mut self.infections[bacteria];
                let mut position = 0usize;
                while position < infection.treatment_tracking_records.len() {
                    let record = infection.treatment_tracking_records[position] as usize;
                    if infection.level[record] <= 0.0 {
                        infection.clear_treatment_tracking(record, base_response);
                        continue;
                    }
                    infection.days_on_treatment[record] =
                        infection.days_on_treatment[record].saturating_add(1);
                    tracking_updates += 1;
                    if failure_enabled
                        && infection.ill(record)
                        && infection.course[record].treatment_drugs
                            & self
                                .treatments
                                .current_mask(infection.person[record] as usize)
                            != 0
                        && infection.treatment_failure_assessed[record] == 0
                        && infection.days_on_treatment[record]
                            >= self.treatment_program.treatment_failure_assessment_day(
                                bacteria,
                                infection.syndrome[record],
                            )
                    {
                        if infection.course_centre.is_some() {
                            let person = infection.person[record] as usize;
                            let access = infection.course[record].failure_access(
                                self.care_population.is_hospitalized(person),
                                regimen::access_draw(seed, timestep, infection.stream[record]),
                            );
                            if let Some(observer) = &mut self.journeys {
                                observer.failure_access(person, bacteria, access);
                            }
                            if access == course::FailureAccess::Deferred {
                                // Keep the original treatment clock and reference level.
                                // Retry only while an indication and a linked drug persist.
                                position += 1;
                                continue;
                            }
                        }
                        failure_assessments += 1;
                        infection.treatment_failure_assessed[record] = 1;
                        let failed = self.treatment_program.treatment_failed(
                            infection.level_at_treatment_start[record],
                            infection.level[record],
                        );
                        checksum = checksum.rotate_left(7)
                            ^ infection.level[record].to_bits()
                            ^ infection.level_at_treatment_start[record]
                                .to_bits()
                                .rotate_left((bacteria % 63) as u32);
                        if failed {
                            // Record `date_last_drug_failure[b_idx]` as sparse history
                            // for the person and bacterium. Clearance and reacquisition
                            // preserve it beyond the current episode.
                            self.treatment_failure_history.record_failure(
                                infection.person[record] as usize,
                                bacteria,
                                timestep
                                    .try_into()
                                    .expect("v3 treatment failure day exceeds i32"),
                            );
                            failure_events.push((
                                bacteria as u8,
                                infection.person[record],
                                record as u32,
                            ));
                        }
                    }
                    position += 1;
                }
            }
        }

        // Collect every eligible restart observation before any person-level
        // regimen mutation. This makes failure/restart overlap explicit rather
        // than relying on an incidental mutual-exclusion invariant.
        let mut restart_events = std::mem::take(&mut self.treatment_restart_scratch);
        restart_events.clear();
        if self.treatment_program.restart_window_enabled() {
            for bacteria in 0..self.infections.len() {
                let infection = &mut self.infections[bacteria];
                let mut position = 0usize;
                while position < infection.restart_tracking_records.len() {
                    let record = infection.restart_tracking_records[position] as usize;
                    let person = infection.person[record] as usize;
                    if infection.course[record].treatment_drugs != 0 {
                        infection.clear_restart_tracking(record);
                        continue;
                    }
                    let cessation_day = infection.drug_stopped_with_infection_day[record] as i64;
                    let elapsed = timestep as i64 - cessation_day;
                    if elapsed > i64::from(self.treatment_program.restart_window_days()) {
                        infection.clear_restart_tracking(record);
                        continue;
                    }
                    // Keep watching until the first *qualifying* day, including
                    // the last day of the window. A quiet day consumes no draw.
                    let episode = &infection.course[record];
                    let onset = episode.most_recent_symptom_onset_day;
                    let recurrence = onset != u32::MAX && i64::from(onset) >= cessation_day;
                    let qualifying = infection.ill(record)
                        && (recurrence
                            || infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0
                            || self.treatment_program.restart_triggered(
                                infection.level[record],
                                infection.level_at_drug_cessation[record],
                            ));
                    if elapsed >= 1 && qualifying && infection.restart_window_assessed[record] == 0
                    {
                        infection.restart_window_assessed[record] = 1;
                        let draw = splitmix64(
                            seed ^ timestep.wrapping_mul(0xA076_1D64_78BD_642F)
                                ^ ((self.global_start + person) as u64)
                                    .wrapping_mul(0xE703_7ED1_A0B4_28DB)
                                ^ (bacteria as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                                ^ 0x243F_6A88_85A3_08D3,
                        );
                        checksum ^= draw.rotate_left((bacteria % 63) as u32)
                            ^ infection.level[record].to_bits();
                        if self.treatment_program.restart_returned(draw) {
                            restart_events.push((
                                bacteria as u8,
                                infection.person[record],
                                record as u32,
                            ));
                            infection.remove_restart_tracking(record);
                        } else {
                            infection.finish_restart_assessment(record);
                        }
                        continue;
                    }
                    position += 1;
                }
            }
        }

        // Record all due failures before a shared switch changes the regimen.
        failures += failure_events.len() as u64;
        failure_events
            .sort_unstable_by_key(|&(bacteria, person, record)| (person, bacteria, record));
        let mut first = 0usize;
        while first < failure_events.len() {
            let person = failure_events[first].1;
            let mut end = first + 1;
            while end < failure_events.len() && failure_events[end].1 == person {
                end += 1;
            }
            let selected = failure_events[first..end]
                .iter()
                .copied()
                .find(|&(bacteria, _, _)| {
                    let draw = self.treatment_failure_event_draw(
                        bacteria as usize,
                        person as usize,
                        timestep,
                        seed,
                    );
                    !self
                        .treatment_program
                        .no_second_line(bacteria as usize, draw)
                })
                .unwrap_or(failure_events[first]);
            let failing = failure_events[first..end]
                .iter()
                .fold(0u64, |mask, &(b, _, _)| mask | (1u64 << b));
            let (switched, abandoned) = self.process_treatment_failure(
                selected.0 as usize,
                failing,
                person as usize,
                timestep,
                seed,
            );
            if let Some(observer) = self.journeys.as_mut() {
                observer.failure(person as usize, failing, switched, abandoned);
            }
            switches += u64::from(switched);
            no_second_line += u64::from(abandoned);
            if switched || abandoned {
                self.treatment_forced_action_by_person[person as usize] = 1;
            }
            first = end;
        }
        self.treatment_failure_scratch = failure_events;

        restart_events
            .sort_unstable_by_key(|&(bacteria, person, record)| (person, bacteria, record));
        for &(bacteria, person, record) in &restart_events {
            let person = person as usize;
            if self.treatment_forced_action_by_person[person] != 0 {
                self.infections[bacteria as usize].finish_restart_assessment(record as usize);
                continue;
            }
            if self.process_treatment_restart(
                bacteria as usize,
                record as usize,
                person,
                timestep,
                seed,
            ) {
                restarts += 1;
                self.treatment_forced_action_by_person[person] = 1;
            }
        }
        self.treatment_restart_scratch = restart_events;

        (
            tracking_updates,
            failure_assessments,
            failures,
            switches,
            no_second_line,
            restarts,
            checksum,
        )
    }

    fn process_treatment_failure(
        &mut self,
        bacteria: usize,
        indications: u64,
        person: usize,
        timestep: u64,
        seed: u64,
    ) -> (bool, bool) {
        let current_mask = self.treatments.ordinary_mask(person);
        if current_mask == 0 || indications == 0 {
            return (false, false);
        }
        let event_draw = self.treatment_failure_event_draw(bacteria, person, timestep, seed);
        if self.treatment_program.no_second_line(bacteria, event_draw) {
            self.replace_indications(person, indications);
            self.note_treatment_state_change(person);
            return (false, true);
        }

        if !self.can_replace(person, indications) {
            return (false, false);
        }
        let recent_mask = self.treatments.recently_used_mask(
            person,
            timestep,
            self.treatment_program.drug_failure_memory_days(),
        );
        let availability_region = treatment_availability_region(
            self.travel_population.current_region(person),
            self.region_living_by_person[person],
        );
        // Select for the failed indications, preserving contraindications.
        let context = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::TreatmentFailure,
            trigger_exclusion_mask: current_mask | recent_mask,
            ..self.selection_for_indications(person, timestep, indications)
        };
        #[cfg(test)]
        {
            self.forced_selection_toxicity_mask_for_test = Some(context.toxicity_avoid_drug_mask);
        }
        let region = self.travel_population.current_region(person) as usize;
        let hospitalized = self.care_population.is_hospitalized(person);
        let available_drug_mask =
            self.treatment_program.available_drug_masks(timestep)[availability_region as usize];
        let profile_exchange = &self.profile_exchange;
        let Some(choice) = self.treatment_program.choose_drug(
            self.empiric.causes(region, hospitalized),
            &self.program,
            context,
            timestep,
            available_drug_mask,
            availability_region,
            splitmix64(event_draw ^ 0x3C6E_F372_FE94_F82B),
            &mut self.treatment_score_scratch,
            &mut self.treatment_weight_scratch,
            |bacteria, drug| {
                profile_exchange.resistance_prevalence(region, bacteria, hospitalized, drug)
            },
        ) else {
            return (false, false);
        };
        let drug = choice.drug as usize;
        #[cfg(test)]
        let drug = self.forced_drug_override_for_test.unwrap_or(drug);
        self.replace_indications(person, indications);
        let response_draw = splitmix64(event_draw ^ 0xA54F_F53A_5F1D_36F1);
        // Preserve the prospective forced-path admission role used by the
        // prior passive counterfactual: stateless and domain-separated from
        // the response/dose role.
        let admission_draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
        let started = self.start_drug_for_tracked_infection(
            person,
            indications,
            drug,
            timestep,
            response_draw,
            admission_draw,
            context,
        );
        (started, false)
    }

    fn treatment_failure_event_draw(
        &self,
        bacteria: usize,
        person: usize,
        timestep: u64,
        seed: u64,
    ) -> u64 {
        splitmix64(
            seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ ((self.global_start + person) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0xBB67_AE85_84CA_A73B,
        )
    }

    fn process_treatment_restart(
        &mut self,
        bacteria: usize,
        record: usize,
        person: usize,
        timestep: u64,
        seed: u64,
    ) -> bool {
        if record >= self.infections[bacteria].len()
            || self.infections[bacteria].person[record] as usize != person
            || self.infections[bacteria].course[record].treatment_drugs != 0
            || !self.infections[bacteria].ill(record)
        {
            if record < self.infections[bacteria].len() {
                self.infections[bacteria].clear_restart_tracking(record);
            }
            return false;
        }
        let stopped_drug = self.infections[bacteria].stopped_drug[record];
        self.infections[bacteria].finish_restart_assessment(record);
        let availability_region = treatment_availability_region(
            self.travel_population.current_region(person),
            self.region_living_by_person[person],
        );
        // BL-08a-(b): the restart fallback runs the ORDINARY selection
        // surface under the Restart trigger. The previously-stopped drug is
        // preferred ONLY if it survives the ordinary scored candidate list
        // (checked inside `choose_drug`); the former availability-plus-true-
        // potency gate - which scored the hidden organism even when the
        // infection was unidentified - is gone.
        let context = TreatmentSelectionContext {
            selection_trigger: TreatmentSelectionTrigger::Restart {
                preferred_drug: (stopped_drug != u8::MAX).then_some(stopped_drug),
            },
            trigger_exclusion_mask: 0,
            ..self.selection_for_indications(person, timestep, 1u64 << bacteria)
        };
        #[cfg(test)]
        {
            self.forced_selection_toxicity_mask_for_test = Some(context.toxicity_avoid_drug_mask);
        }
        let region = self.travel_population.current_region(person) as usize;
        let hospitalized = self.care_population.is_hospitalized(person);
        let available_drug_mask =
            self.treatment_program.available_drug_masks(timestep)[availability_region as usize];
        let profile_exchange = &self.profile_exchange;
        let drug = self
            .treatment_program
            .choose_drug(
                self.empiric.causes(region, hospitalized),
                &self.program,
                context,
                timestep,
                available_drug_mask,
                availability_region,
                splitmix64(
                    seed ^ timestep.wrapping_mul(0x4528_21E6_38D0_1377)
                        ^ ((self.global_start + person) as u64).wrapping_mul(0xBE54_66CF_34E9_0C6C)
                        ^ (bacteria as u64).rotate_left(31),
                ),
                &mut self.treatment_score_scratch,
                &mut self.treatment_weight_scratch,
                |bacteria, drug| {
                    profile_exchange.resistance_prevalence(region, bacteria, hospitalized, drug)
                },
            )
            .map(|choice| choice.drug as usize);
        #[cfg(test)]
        let drug = drug.map(|drug| self.forced_drug_override_for_test.unwrap_or(drug));
        drug.is_some_and(|drug| {
            let response_draw = splitmix64(seed ^ 0xC0AC_29B7_C97C_50DD ^ timestep ^ person as u64);
            let admission_draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
            self.start_drug_for_tracked_infection(
                person,
                1u64 << bacteria,
                drug,
                timestep,
                response_draw,
                admission_draw,
                context,
            )
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn start_drug_for_tracked_infection(
        &mut self,
        person: usize,
        indications: u64,
        drug: usize,
        timestep: u64,
        response_draw: u64,
        admission_draw: u64,
        selection_context: TreatmentSelectionContext,
    ) -> bool {
        let indications = if cdi::oral_choice(selection_context.identified_bacteria_mask, drug) {
            indications & cdi::BIT
        } else {
            indications
        };
        if self.treatments.ordinary_mask(person) & (1u64 << drug) != 0 {
            self.continue_route(
                person,
                drug,
                timestep,
                selection_context.identified_bacteria_mask,
                admission_draw,
            );
            self.register_course(
                person,
                indications,
                drug,
                timestep,
                selection_context,
                false,
            );
            self.link_prescription(person, indications, drug, response_draw);
            return true;
        }
        let course_context = if self.treatments.context_tracking_enabled() {
            self.course_context(person, selection_context)
        } else {
            TreatmentUseContext::None
        };
        let prior_mask = self.treatments.current_mask(person);
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        let prior_current = self.treatments.has_current_drug(person, drug);
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        let prior_context = self
            .treatments
            .records_for_person(person)
            .find(|exposure| exposure.drug as usize == drug)
            .map(|exposure| exposure.context)
            .unwrap_or(TreatmentUseContext::None);
        // BL-08a-(d): the forced switch/restart start reuses the ROUTINE
        // initial-level rule, including the identified-infection
        // double-dose draw (Appendix B.1's trigger-agnostic parameter
        // scope). The former exemption - always the plain initial level -
        // was an undocumented asymmetry against the candidate's own
        // routine-start semantics.
        let dose_draw = splitmix64(response_draw ^ 0x3C6E_F372_FE94_F82B);
        let start_level = self.treatment_program.initial_level_for_start(
            drug,
            selection_context.identified_bacteria_mask != 0,
            dose_draw,
        );
        let start_outcome = self.treatments.start_with_context(
            person,
            drug,
            timestep.min(u32::MAX as u64) as u32,
            start_level,
            course_context,
        );
        self.record_schema6_targeted_start(
            person,
            course_context,
            start_outcome,
            selection_context.identified_bacteria_mask,
        );
        #[cfg(feature = "r8-23-eligibility-telemetry")]
        record_uti_course_action(selection_context, drug, start_outcome);
        #[cfg(feature = "prophylaxis-pool-telemetry")]
        {
            let stored_context_after = self
                .treatments
                .records_for_person(person)
                .find(|exposure| exposure.drug as usize == drug)
                .map(|exposure| exposure.context)
                .unwrap_or(TreatmentUseContext::None);
            record_prophylaxis_course_action(
                timestep,
                selection_context,
                drug,
                course_context,
                start_outcome,
                prior_current,
                prior_context,
                stored_context_after,
            );
        }
        if start_outcome != TreatmentStartOutcome::Started {
            return false;
        }
        self.current_state_drug_started(person, drug, prior_mask);
        let single_outpatient =
            self.register_course(person, indications, drug, timestep, selection_context, true);
        self.link_prescription(person, indications, drug, response_draw);
        self.note_treatment_state_change(person);
        if !single_outpatient
            && self
                .treatment_program
                .requires_parenteral_placement(drug, selection_context.nonsevere_community)
            && self.apply_treatment_triggered_admission(person, drug, timestep, admission_draw)
        {
            self.observe_sti_admission(indications, timestep);
        }
        true
    }

    fn stop_treatment_mask(&mut self, person: usize, mut mask: u64) {
        while mask != 0 {
            let drug = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            // Only `Some` indicates a change from 1 to 0 in the current bit.
            if !self.planned_courses.holds(person, drug)
                && self.treatments.stop(person, drug).is_some()
            {
                self.unlink_withdrawn_drug(person, drug);
                self.current_state_drug_stopped(person, drug);
            }
        }
    }

    /// Walk `person`'s own records to find bacteria with infection levels above the
    /// threshold. The treatment hooks share this walk to avoid scanning the slab.
    fn above_eps_bacteria_for_person(&self, person: usize) -> impl Iterator<Item = usize> + '_ {
        self.person_infections
            .records_for_person(person)
            .filter(|reference| {
                self.infections[reference.bacteria as usize].level[reference.record as usize]
                    > INFECTION_EPS
            })
            .map(|reference| reference.bacteria as usize)
    }

    /// Recompute S81, the person's canonical primary syndrome, from their sparse
    /// infection links. Skip the bacterium named by `transition` and include its changed
    /// record exactly once if active. Acquisition already installed the link, while
    /// steady-state replacement activates the record before insertion. Likewise,
    /// deactivation excludes the record whether removal already unlinked it or a
    /// threshold crossing left its link intact.
    fn canonical_primary_syndrome(
        &self,
        person: usize,
        transition: Option<(usize, usize, bool)>,
    ) -> u8 {
        let transitioned_bacteria = transition.map(|(bacteria, _, _)| bacteria);
        let mut primary_bacteria = usize::MAX;
        let mut primary_syndrome = 0u8;
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            if transitioned_bacteria == Some(bacteria) {
                continue;
            }
            let record = reference.record as usize;
            let infection = &self.infections[bacteria];
            if infection.level[record] <= INFECTION_EPS {
                continue;
            }
            let syndrome = infection.syndrome[record] as usize;
            if bacteria < primary_bacteria && (1..=10).contains(&syndrome) {
                primary_bacteria = bacteria;
                primary_syndrome = syndrome as u8;
            }
        }
        if let Some((bacteria, syndrome, true)) = transition {
            if bacteria < primary_bacteria && (1..=10).contains(&syndrome) {
                primary_syndrome = syndrome as u8;
            }
        }
        primary_syndrome
    }

    fn refresh_primary_syndrome_after_transition(
        &mut self,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        activated: bool,
    ) {
        let primary =
            self.canonical_primary_syndrome(person, Some((bacteria, syndrome, activated)));
        current_state::set_primary_syndrome(
            &self.daily_summary_exchange,
            &mut self.current_state,
            self.worker_id,
            person,
            primary,
        );
    }

    fn flush_syndrome_primary_transitions(&mut self) {
        let mut transitions = std::mem::take(&mut self.syndrome_primary_transition_scratch);
        for &packed in &transitions {
            let activated = packed & SYNDROME_PRIMARY_ACTIVATION_BIT != 0;
            let person = ((packed >> 16) & u64::from(u32::MAX)) as usize;
            let bacteria = ((packed >> 8) & u64::from(u8::MAX)) as usize;
            let syndrome = (packed & u64::from(u8::MAX)) as usize;
            self.refresh_primary_syndrome_after_transition(person, bacteria, syndrome, activated);
        }
        transitions.clear();
        self.syndrome_primary_transition_scratch = transitions;
        debug_assert!(
            self.syndrome_primary_transition_scratch.is_empty(),
            "S81 transition scratch must be empty at the bacterium boundary"
        );
    }

    #[cfg(test)]
    fn syndrome_primary_transition_scratch_memory_for_test(&self) -> (usize, usize, usize, usize) {
        (
            self.syndrome_primary_transition_scratch.len(),
            self.syndrome_primary_transition_scratch.capacity() * std::mem::size_of::<u64>(),
            self.syndrome_primary_transition_len_high_water_for_test,
            self.syndrome_primary_transition_capacity_high_water_for_test
                * std::mem::size_of::<u64>(),
        )
    }

    /// Add a current drug for `person` only on `TreatmentStartOutcome::Started`. A
    /// same-drug `Refreshed` start leaves membership unchanged.
    fn current_state_drug_started(&mut self, person: usize, drug: usize, prior_mask: u64) {
        // A second indication can start without another physical drug.
        if prior_mask & (1u64 << drug) != 0 {
            return;
        }
        self.cdi.start(person, drug);
        current_state::treatment_drug_started(
            &self.daily_summary_exchange,
            &self.current_state,
            self.worker_id,
            person,
            drug,
            prior_mask,
            self.v1_output_region(person),
            self.program.drug_count(),
            self.above_eps_bacteria_for_person(person),
        );
    }

    /// Remove one current drug for `person`.
    fn current_state_drug_stopped(&mut self, person: usize, drug: usize) {
        if self.treatments.ordinary_mask(person) & (1u64 << drug) == 0 {
            if let Some(observer) = self.journeys.as_mut() {
                observer.end_course(person, drug);
            }
            self.planned_courses
                .close(person, drug, &mut self.sti_summary);
        }
        if self.treatments.has_current_drug(person, drug) {
            return;
        }
        self.cdi.stop(person, drug);
        current_state::treatment_drug_stopped(
            &self.daily_summary_exchange,
            &self.current_state,
            self.worker_id,
            person,
            drug,
            self.treatments.current_mask(person),
            self.v1_output_region(person),
            self.program.drug_count(),
            self.above_eps_bacteria_for_person(person),
        );
    }

    /// Add one above-epsilon record for `person`.
    fn current_state_infection_activated(
        &mut self,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        stored_resistance_positive: bool,
    ) {
        let mask = self.treatments.current_mask(person);
        current_state::infection_activated(
            &self.daily_summary_exchange,
            &mut self.current_state,
            self.worker_id,
            person,
            bacteria,
            syndrome,
            self.program
                .included_in_clinical_population_summary(bacteria),
            stored_resistance_positive,
            mask,
            self.program.drug_count(),
        );
        self.refresh_primary_syndrome_after_transition(person, bacteria, syndrome, true);
    }

    /// Remove one record from `person`'s above-epsilon count.
    fn current_state_infection_deactivated(
        &mut self,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        stored_resistance_positive: bool,
    ) {
        let mask = self.treatments.current_mask(person);
        current_state::infection_deactivated(
            &self.daily_summary_exchange,
            &mut self.current_state,
            self.worker_id,
            person,
            bacteria,
            syndrome,
            self.program
                .included_in_clinical_population_summary(bacteria),
            stored_resistance_positive,
            mask,
            self.program.drug_count(),
        );
        self.refresh_primary_syndrome_after_transition(person, bacteria, syndrome, false);
    }

    fn note_treatment_state_change(&mut self, person: usize) {
        self.mark_treatment_context_dirty(person);
        let blocking = u8::from(
            self.treatments
                .active_records_for_person(person)
                .any(|active| {
                    active.is_current()
                        && self.treatments.ordinary_mask(person) & (1u64 << active.drug) != 0
                        && self
                            .care_program
                            .discharge_blocking_drug(active.drug as usize)
                }),
        );
        if blocking != self.discharge_blocking_drugs_by_person[person] {
            self.discharge_blocking_drugs_by_person[person] = blocking;
            self.mark_care_dirty(person);
        }
    }

    #[inline]
    fn output_effective_drug_mask_for_person_bacteria(
        &self,
        person: usize,
        bacteria: usize,
    ) -> u64 {
        let Some(reference) = self.person_infections.find_bacteria(person, bacteria) else {
            return 0;
        };
        self.infections[bacteria].output_effective_drug_mask(reference.record as usize)
    }

    fn current_targeted_drug_mask(&self, person: usize) -> u64 {
        self.treatments
            .records_for_person(person)
            .filter(|exposure| {
                exposure.is_current() && exposure.context == TreatmentUseContext::Targeted
            })
            .fold(0u64, |mask, exposure| {
                mask | (1u64 << exposure.drug as usize)
            })
    }

    fn observe_clinical_effective_therapy(&mut self, timestep: u64) {
        let Some(mut outputs) = self.clinical_episode_outputs.take() else {
            return;
        };
        let day: u32 = timestep
            .try_into()
            .expect("clinical episode output day exceeds u32");
        outputs.observe_effective(day, |person, bacteria| {
            self.output_effective_drug_mask_for_person_bacteria(person, bacteria)
                & self.treatments.current_mask(person)
                != 0
        });
        self.clinical_episode_outputs = Some(outputs);
    }

    fn reconcile_recovered_clinical_episodes(&mut self) {
        let Some(mut outputs) = self.clinical_episode_outputs.take() else {
            return;
        };
        outputs.close_recovered(|person, bacteria| {
            self.person_infections
                .find_bacteria(person, bacteria)
                .is_some_and(|reference| {
                    let infection = &self.infections[bacteria];
                    let record = reference.record as usize;
                    infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0
                        || infection.course[record].sepsis_open()
                })
        });
        self.clinical_episode_outputs = Some(outputs);
    }

    fn observe_clinical_death_day(&mut self, person: usize, timestep: u64) {
        let Some(mut outputs) = self.clinical_episode_outputs.take() else {
            return;
        };
        let day: u32 = timestep
            .try_into()
            .expect("clinical episode output day exceeds u32");
        let origin_retained = self.daily_summary.enabled();
        let hospitalized = self.care_population.is_hospitalized(person);
        let testing_rates = self.testing_program.daily_rates(timestep);
        // Current-v1 returns from the person's rule path immediately after a
        // death. Its B22 scan therefore sees the last stored D16 activity
        // snapshot; same-day treatment changes cannot manufacture activity
        // after that stage was skipped.
        outputs.observe_effective_for_person(day, person, |bacteria| {
            self.output_effective_drug_mask_for_person_bacteria(person, bacteria)
                & self.treatments.current_mask(person)
                != 0
        });
        for reference in self.person_infections.records_for_person(person) {
            let bacteria = reference.bacteria as usize;
            let record = reference.record as usize;
            let infection = &self.infections[bacteria];
            let active_now = infection.level[record] > INFECTION_EPS;
            let symptomatic =
                infection.clinical_flags[record] & INFECTION_CLINICAL_SYMPTOMATIC != 0;
            let eligible = self.testing
                && self
                    .program
                    .included_in_clinical_population_summary(bacteria)
                && active_now
                && symptomatic
                && self.testing_program.identification_eligible(
                    bacteria,
                    timestep,
                    infection.clearance_duration_days[record],
                    testing_rates,
                );
            let identified = active_now && infection.diagnostic_slot[record] != NO_DIAGNOSTIC_SLOT;
            let resistance_ready = active_now
                && infection.clinical_flags[record] & INFECTION_RESISTANCE_RESULT_READY != 0;
            let observe_treatment = eligible || outputs.diagnostic_is_open(person, bacteria);
            let targeted_started_today = self
                .schema6_targeted_starts
                .get(&person)
                .is_some_and(|mask| mask & (1u64 << bacteria) != 0);
            let effective_targeted = observe_treatment
                && self.output_effective_drug_mask_for_person_bacteria(person, bacteria)
                    & self.current_targeted_drug_mask(person)
                    != 0;
            outputs.observe_diagnostic(
                day,
                origin_retained,
                person,
                bacteria,
                hospitalized,
                eligible,
                identified,
                resistance_ready,
                targeted_started_today,
                effective_targeted,
                active_now,
            );
        }
        outputs.close_person_death(person);
        self.clinical_episode_outputs = Some(outputs);
    }

    // A consultation for an unrelated episode does not confer supportive care.
    fn sepsis_support_today(&self, person: usize) -> bool {
        if self.care_population.is_hospitalized(person) {
            return true;
        }
        self.person_infections
            .records_for_person(person)
            .any(|reference| {
                let inf = &self.infections[reference.bacteria as usize];
                let i = reference.record as usize;
                inf.clinical_flags[i] & INFECTION_CLINICAL_SEPSIS != 0
                    && if inf.course_centre.is_some() {
                        inf.course[i].consulted()
                    } else {
                        is_under_medical_care(
                            false,
                            self.treatments.on_any_current_drug(person),
                            self.identified_infections_by_person[person] != 0,
                        )
                    }
            })
    }

    fn progress_sepsis_onset(&mut self, timestep: u64, seed: u64) -> (u64, u64, u64) {
        // The preceding hospital stage sees the carried flag. Clear it now,
        // before any onset, treatment or mortality observation. A sparse key
        // is only a hint: removal, death, recovery or rebound can invalidate
        // it without requiring a scan of this list on every retirement.
        self.recent_sepsis_recoveries
            .retain(|_, day| timestep.saturating_sub(*day) < course::SEPSIS_CLEAR_DAYS);
        let mut pending = std::mem::take(&mut self.pending_lingering_sepsis_clears);
        for &(person, bacteria) in &pending {
            let Some(reference) = self.person_infections.find_bacteria(person, bacteria) else {
                continue;
            };
            let record = reference.record as usize;
            if self.alive_by_person[person] != 1
                || self.infections[bacteria].clinical_flags[record] & INFECTION_CLINICAL_SEPSIS == 0
                || self.infections[bacteria].level[record] > INFECTION_EPS
            {
                continue;
            }
            if self.infections[bacteria].course_centre.is_some() {
                let site = self.infections[bacteria].syndrome[record] as usize;
                self.course_by_syndrome[site].sepsis_ended_clearance += 1;
            }
            self.infections[bacteria].clinical_flags[record] &= !INFECTION_CLINICAL_SEPSIS;
            decrement_person_count(
                &mut self.sepsis_infections_by_person[person],
                &mut self.sepsis_people,
            );
            self.sepsis_records_by_bacteria[bacteria] -= 1;
            if self.sepsis_infections_by_person[person] == 0 {
                self.recent_sepsis_recoveries.insert(person, timestep);
            }
            if self.hospitalization {
                self.mark_care_dirty(person);
            }
            self.mark_treatment_context_dirty(person);
        }
        // A flag released on entry to this stage has its first clear day
        // today, unlike one released by yesterday's recovery draw.
        pending.sort_unstable();
        let mut evaluations = 0u64;
        let mut onsets = 0u64;
        let mut checksum = 0x6A09_E667_F3BC_C909u64;
        let age_delta = self.age_delta_at(timestep);
        let clinical_program = &self.clinical_program;
        let acquisition_population = &self.acquisition_population;
        let age_at_anchor = &self.age_days_at_anchor_by_person;
        let region_living = &self.region_living_by_person;
        let immunodeficient = &self.immunodeficient_by_person;
        let active_above_eps_infections = &self.active_above_eps_infections_by_person;
        let treatments = &self.treatments;
        let clinical_episode_outputs = &mut self.clinical_episode_outputs;
        let identified_infections = &self.identified_infections_by_person;
        let sepsis_counts = &mut self.sepsis_infections_by_person;
        let sepsis_people = &mut self.sepsis_people;
        let sepsis_records_by_bacteria = &mut self.sepsis_records_by_bacteria;
        let hospitalization = self.hospitalization;
        let care_dirty = &mut self.care_dirty_by_person;
        let care_dirty_people = &mut self.care_dirty_people;
        let treatment_dirty = &mut self.treatment_context_dirty_by_person;
        let treatment_dirty_people = &mut self.treatment_context_dirty_people;
        let mortality_program = &self.mortality_program;
        let acute_mortality = &mut self.acute_mortality;
        let daily_summary = &mut self.daily_summary;
        acute_mortality.begin_day();
        let day = u32::try_from(timestep).expect("clinical day exceeds u32");
        let mut confirmed_recoveries = false;

        for bacteria_idx in 0..self.program.bacteria_count() {
            let sti_kind = sti::kind(bacteria_idx);
            let infection = &mut self.infections[bacteria_idx];
            for record in 0..infection.len() {
                let person = infection.person[record] as usize;
                let person_context = acquisition_population.context(person);
                let general = infection.course_centre.is_some();
                let episode = &mut infection.course[record];
                let contact_draw = unit_f64(splitmix64(
                    seed ^ infection.stream[record]
                        ^ timestep.rotate_left(41)
                        ^ 0xAA32_2BB1_A2D2_8E7D,
                ));
                if general {
                    episode.assess_contact(
                        timestep as u32,
                        infection.clinical_flags[record],
                        person_context.in_hospital,
                        contact_draw,
                    );
                }
                let context = SepsisOnsetContext {
                    age_days: age_at_delta(age_at_anchor[person], age_delta),
                    // Current-v1 uses the person's home region here even
                    // while travel changes acquisition exposure.
                    region: region_living[person] as usize,
                    // The systemic risk replaces (never adds to) the primary-site term.
                    syndrome: if general && episode.bloodstream_involvement {
                        course::BLOOD as usize
                    } else {
                        infection.syndrome[record] as usize
                    },
                    immunodeficient: immunodeficient[person] != 0,
                    hospitalized: person_context.in_hospital,
                    under_care: if general {
                        person_context.in_hospital || episode.consulted()
                    } else {
                        is_under_medical_care(
                            person_context.in_hospital,
                            treatments.on_any_current_drug(person),
                            identified_infections[person] != 0,
                        )
                    },
                    // The H. pylori co-infection rule in clinical.rs requires another
                    // infection strictly above `INFECTION_EPS` (rules:2759-2777).
                    // Occupancy alone is insufficient.
                    active_infections: active_above_eps_infections[person],
                };
                let local_sti = sti_kind.is_some() && !episode.bloodstream_involvement;
                if self.clinical_progression
                    && !local_sti
                    && infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS == 0
                    && !(general && episode.quiet_control(infection.clinical_flags[record]))
                    && infection.level[record] > INFECTION_EPS
                {
                    // Corrected upstream agreement: official `ba6e48c`
                    // drew sepsis onset for any `current_level > 0.0`
                    // (rules:2689), but `UCL/amr` 2e75f430 now gates onset
                    // at `infection_is_active` (strictly above
                    // INFECTION_EPS), exactly matching V3: a fading
                    // below-threshold record draws no onset until it
                    // ordinary-rebounds above the threshold.
                    let probability = clinical_program.sepsis_onset_probability(
                        bacteria_idx,
                        infection.level[record],
                        infection.clearance_duration_days[record],
                        context,
                    );
                    evaluations += 1;
                    let global_person = self.global_start + person;
                    let draw = splitmix64(
                        seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                            ^ (global_person as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                            ^ (bacteria_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                            ^ 0xBB67_AE85_84CA_A73B,
                    );
                    checksum = checksum.rotate_left(7)
                        ^ probability.to_bits()
                        ^ (global_person as u64).rotate_left((bacteria_idx % 63) as u32);
                    if unit_f64(draw) < probability {
                        infection.clinical_flags[record] |= INFECTION_CLINICAL_SEPSIS;
                        infection.sepsis_duration_days[record] = 0;
                        let new_episode = episode.enter_sepsis(day);
                        if general {
                            episode.treatment_review = true;
                        }
                        if general && !episode.consulted() {
                            episode.review_due = true;
                            episode.assess_contact(
                                timestep as u32,
                                infection.clinical_flags[record],
                                person_context.in_hospital,
                                contact_draw,
                            );
                        }
                        record_sepsis_onset_person(
                            &mut sepsis_counts[person],
                            sepsis_people,
                            daily_summary,
                            new_episode && !self.recent_sepsis_recoveries.contains_key(&person),
                        );
                        sepsis_records_by_bacteria[bacteria_idx] += 1;
                        if hospitalization {
                            mark_person_once(person, care_dirty, care_dirty_people);
                        }
                        mark_person_once(person, treatment_dirty, treatment_dirty_people);
                        if new_episode {
                            onsets += 1;
                            daily_summary.add_bacteria(
                                DailyBacteriaCount::NewSepsisCases,
                                bacteria_idx,
                                1,
                            );
                            if let Some(outputs) = clinical_episode_outputs.as_mut() {
                                let clinical_output_day: u32 = timestep
                                    .try_into()
                                    .expect("clinical episode output day exceeds u32");
                                let effective_at_onset = infection
                                    .output_effective_drug_mask(record)
                                    & treatments.current_mask(person)
                                    != 0;
                                outputs.start_sepsis(
                                    clinical_output_day,
                                    daily_summary.enabled(),
                                    person,
                                    bacteria_idx,
                                    sepsis_onset_field(
                                        treatments,
                                        person,
                                        if effective_at_onset {
                                            EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD
                                        } else {
                                            0.0
                                        },
                                    ),
                                    effective_at_onset,
                                );
                            }
                        }
                    }
                }
                let episode = &mut infection.course[record];
                // A clinical recovery on yesterday's step 8 was provisional.
                // If today's onset draw did not resume it, no more onsets can
                // occur today. Close before attributing today's drugs or death.
                if infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS == 0 {
                    if episode.sepsis_open()
                        && !(infection.level[record] <= INFECTION_EPS
                            && pending.binary_search(&(person, bacteria_idx)).is_ok())
                    {
                        episode.finish_sepsis();
                        confirmed_recoveries = true;
                    }
                    if local_sti {
                        continue;
                    }
                }
                // Mortality remains active-gated independently of the
                // carried-flag lifecycle. A lingering record contributes no
                // sepsis or non-sepsis exposure, including a seeded stale
                // flag that was not produced by a queued down-crossing.
                if infection.level[record] > INFECTION_EPS {
                    if infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS != 0 {
                        acute_mortality.observe_sepsis(
                            person,
                            infection.level[record],
                            episode.sepsis_elapsed(day, infection.sepsis_duration_days[record]),
                            mortality_program.sepsis_bacteria_override(bacteria_idx),
                        );
                    } else {
                        let probability = mortality_program.infection_non_sepsis_probability(
                            bacteria_idx,
                            infection.syndrome[record] as usize,
                            infection.level[record],
                            context.age_days,
                            context.immunodeficient,
                            context.hospitalized,
                        );
                        if probability > 0.0 {
                            acute_mortality.observe_non_sepsis(person, probability);
                        }
                    }
                }
            }
        }
        pending.clear();
        self.pending_lingering_sepsis_clears = pending;
        if confirmed_recoveries {
            self.reconcile_recovered_clinical_episodes();
        }
        (evaluations, onsets, checksum)
    }

    fn progress_sepsis_recovery(&mut self, timestep: u64, seed: u64) -> (u64, u64, u64) {
        let mut evaluations = 0u64;
        let mut recoveries = 0u64;
        let mut checksum = 0x510E_527F_ADE6_82D1u64;
        let age_delta = self.age_delta_at(timestep);
        let minimum_duration = self.clinical_program.sepsis_minimum_duration_days();
        let clinical_program = &self.clinical_program;
        let age_at_anchor = &self.age_days_at_anchor_by_person;
        let region_living = &self.region_living_by_person;
        let immunodeficient = &self.immunodeficient_by_person;
        let care_population = &self.care_population;
        let sepsis_counts = &mut self.sepsis_infections_by_person;
        let sepsis_people = &mut self.sepsis_people;
        let sepsis_records_by_bacteria = &mut self.sepsis_records_by_bacteria;
        let hospitalization = self.hospitalization;
        let care_dirty = &mut self.care_dirty_by_person;
        let care_dirty_people = &mut self.care_dirty_people;
        let treatment_dirty = &mut self.treatment_context_dirty_by_person;
        let treatment_dirty_people = &mut self.treatment_context_dirty_people;

        for bacteria_idx in 0..self.program.bacteria_count() {
            let infection = &mut self.infections[bacteria_idx];
            for record in 0..infection.len() {
                if infection.clinical_flags[record] & INFECTION_CLINICAL_SEPSIS == 0 {
                    continue;
                }
                let person = infection.person[record] as usize;
                // Defensive low-level clear for seeded or otherwise stale
                // flagged state. Ordinary positive down-crossings occur
                // later today and clear at tomorrow's onset stage; this
                // branch still consumes no recovery draw.
                if !(infection.level[record] > INFECTION_EPS) {
                    infection.clinical_flags[record] &= !INFECTION_CLINICAL_SEPSIS;
                    decrement_person_count(&mut sepsis_counts[person], sepsis_people);
                    if sepsis_counts[person] == 0 {
                        self.recent_sepsis_recoveries.insert(person, timestep);
                    }
                    sepsis_records_by_bacteria[bacteria_idx] -= 1;
                    if hospitalization {
                        mark_person_once(person, care_dirty, care_dirty_people);
                    }
                    mark_person_once(person, treatment_dirty, treatment_dirty_people);
                    continue;
                }
                let duration = infection.sepsis_duration_days[record];
                let mut recovered = false;
                if i32::from(duration) >= minimum_duration {
                    let context = SepsisRecoveryContext {
                        age_days: age_at_delta(age_at_anchor[person], age_delta),
                        region: region_living[person] as usize,
                        immunodeficient: immunodeficient[person] != 0,
                        hospitalized: care_population.is_hospitalized(person),
                    };
                    let probability = clinical_program
                        .sepsis_recovery_probability(infection.level[record], context);
                    evaluations += 1;
                    let global_person = self.global_start + person;
                    let draw = splitmix64(
                        seed ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
                            ^ (global_person as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
                            ^ (bacteria_idx as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
                            ^ 0x1F83_D9AB_FB41_BD6B,
                    );
                    checksum = checksum.rotate_left(11)
                        ^ probability.to_bits()
                        ^ (global_person as u64).rotate_right((bacteria_idx % 63) as u32);
                    if unit_f64(draw) < probability {
                        infection.clinical_flags[record] &= !INFECTION_CLINICAL_SEPSIS;
                        decrement_person_count(&mut sepsis_counts[person], sepsis_people);
                        if sepsis_counts[person] == 0 {
                            self.recent_sepsis_recoveries.insert(person, timestep);
                        }
                        sepsis_records_by_bacteria[bacteria_idx] -= 1;
                        if hospitalization {
                            mark_person_once(person, care_dirty, care_dirty_people);
                        }
                        mark_person_once(person, treatment_dirty, treatment_dirty_people);
                        if infection.course_centre.is_some() {
                            self.course_by_syndrome[infection.syndrome[record] as usize]
                                .sepsis_ended_recovery += 1;
                        }
                        recoveries += 1;
                        recovered = true;
                    }
                }
                if !recovered {
                    infection.sepsis_duration_days[record] = duration.saturating_add(1);
                }
            }
        }
        (evaluations, recoveries, checksum)
    }

    #[inline]
    fn age_delta_at(&self, timestep: u64) -> u32 {
        timestep
            .saturating_sub(self.age_anchor_day.unwrap_or(timestep))
            .saturating_add(1)
            .min(u32::MAX as u64) as u32
    }

    fn remove_microbiome_record(&mut self, person: usize, bacteria: usize) {
        let mask = self.microbiomes.mask(person, bacteria);
        let profile = self.microbiomes.remove(person, bacteria);
        self.finish_microbiome_removal(person, bacteria, mask, profile);
    }

    fn remove_microbiome_record_with_profile(
        &mut self,
        person: usize,
        bacteria: usize,
        profile: GenotypeProfileId,
    ) {
        let mask = self.microbiomes.mask(person, bacteria);
        self.microbiomes.remove_known_pair(person, bacteria);
        self.finish_microbiome_removal(person, bacteria, mask, profile);
    }

    fn finish_microbiome_removal(
        &mut self,
        person: usize,
        bacteria: usize,
        removed_mask: u64,
        profile: GenotypeProfileId,
    ) {
        let prepared_hgt_transition = self.hgt_donor_index.as_ref().and_then(|index| {
            index.prepare_microbiome_transition(person, bacteria, removed_mask, 0)
        });
        let infection_present =
            if prepared_hgt_transition.is_some() || !self.deferred_carrier_reconciliation {
                self.acquisition_population.is_infected(bacteria, person)
            } else {
                false
            };
        if let Some(prepared) = prepared_hgt_transition {
            self.hgt_donor_index
                .as_mut()
                .expect("v3 prepared HGT transition lost its donor index")
                .apply_prepared_microbiome_transition(prepared, infection_present);
        }
        if !self.deferred_carrier_reconciliation && infection_present {
            let reference = self
                .person_infections
                .find_bacteria(person, bacteria)
                .expect("v3 infected acquisition state must have an infection record");
            let record = reference.record as usize;
            // Update every record's flag. Only above-epsilon records count under
            // `13e99a3`.
            let above_eps = self.infections[bacteria].level[record] > INFECTION_EPS;
            let flags = &mut self.infections[bacteria].clinical_flags[record];
            debug_assert_ne!(*flags & INFECTION_CARRIER, 0);
            *flags &= !INFECTION_CARRIER;
            if above_eps {
                self.daily_summary_exchange
                    .decrement_infection_context_stock(
                        self.worker_id,
                        DailyInfectionContextStock::CarrierInfections,
                        bacteria,
                    );
                if *flags & INFECTION_ANY_RESISTANCE != 0 {
                    self.daily_summary_exchange
                        .decrement_infection_context_stock(
                            self.worker_id,
                            DailyInfectionContextStock::ResistantCarrierInfections,
                            bacteria,
                        );
                }
            }
        }
        self.microbiome_genotypes
            .deactivate(&self.program, bacteria, profile);
        self.acquisition_population
            .set_microbiome(bacteria, person, false);
    }

    fn progress_microbiome_resistance_record(
        &mut self,
        bacteria: usize,
        person: usize,
        timestep: u64,
        seed: u64,
        active_drugs: u64,
        hospitalized: bool,
        schedule_in_wheel: bool,
    ) -> (u64, u64) {
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        let context =
            microbiome_resistance_context(self.treatments.active_generation(person), hospitalized);
        // Repair host-ineligible bits using the actual raw mask before computing the due
        // day or applying a transition. Repair forces a context refresh so the next due
        // day uses the sanitized state. Valid records are unchanged.
        let repaired = repair_microbiome_stored_record(
            &self.program,
            &mut self.microbiomes,
            &mut self.microbiome_genotypes,
            &mut self.hgt_donor_index,
            &self.acquisition_population,
            person,
            bacteria,
            #[cfg(feature = "v3-versioned-pair-events")]
            MicrobiomeRepairSchedule::CallerInstallsImmediate,
            #[cfg(feature = "v3-versioned-pair-events")]
            &mut self.microbiome_resistance_wheel,
            #[cfg(feature = "v3-versioned-pair-events")]
            &mut self.microbiome_resistance_dirty_pairs,
        );
        let (old_mask, old_profile) = self.microbiomes.mask_profile(person, bacteria);
        let event_seed =
            microbiome_resistance_event_seed(seed, timestep, self.global_start + person, bacteria);
        #[cfg(feature = "v3-versioned-pair-events")]
        if repaired {
            // The due event used the old mask. Discard it without applying the
            // transition. Repair already invalidated the old version, and
            // `schedule_microbiome_resistance` advances the version again when installing
            // the single replacement. Valid records skip this branch.
            //
            // The loop already drained the level-0 bucket for day T. Inserting at T would
            // strand an event until the bucket wraps, so start the normal next-due stream
            // at T+1. At `T = u32::MAX - 1`, T+1 is the reserved unscheduled sentinel.
            // Both wheel methods skip insertion for that sentinel, leaving the pair
            // unscheduled after the two version advances. Never clamp the result back
            // into the drained bucket.
            let replacement_due = self
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    bacteria,
                    old_mask,
                    active_drugs,
                    hospitalized,
                    timestep.saturating_add(1),
                    event_seed ^ 0x4528_21E6_38D0_1377,
                );
            self.schedule_microbiome_resistance(person, bacteria, replacement_due, timestep);
            return (0, 0);
        }
        let _ = repaired;
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            let mut due = self.microbiomes.reversion_due(person, bacteria);
            if self.microbiomes.resistance_context(person, bacteria) != context {
                due = self
                    .resistance_program
                    .schedule_microbiome_transition_on_or_after(
                        bacteria,
                        old_mask,
                        active_drugs,
                        hospitalized,
                        timestep,
                        event_seed ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM,
                    );
                self.microbiomes.set_reversion_due(person, bacteria, due);
                self.microbiomes
                    .set_resistance_context(person, bacteria, context);
                if schedule_in_wheel {
                    self.microbiome_resistance_wheel.schedule(
                        microbiome_pair(person, bacteria, self.program.bacteria_count()),
                        due,
                        timestep,
                    );
                }
            }
            if due == MICROBIOME_REVERSION_UNSCHEDULED || due as u64 > timestep {
                return (0, 0);
            }
        }

        let transition = self.resistance_program.scheduled_microbiome_transition(
            bacteria,
            old_mask,
            active_drugs,
            hospitalized,
            event_seed ^ 0x082E_FA98_EC4E_6C89,
        );
        let next_due = self
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                bacteria,
                transition.any_mask,
                active_drugs,
                hospitalized,
                timestep.saturating_add(1),
                event_seed ^ 0x4528_21E6_38D0_1377,
            );
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            self.microbiomes
                .set_reversion_due(person, bacteria, next_due);
            if schedule_in_wheel {
                self.microbiome_resistance_wheel.schedule(
                    microbiome_pair(person, bacteria, self.program.bacteria_count()),
                    next_due,
                    timestep,
                );
            }
        }
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            debug_assert!(schedule_in_wheel);
            self.schedule_microbiome_resistance(person, bacteria, next_due, timestep);
        }
        if transition.any_mask != old_mask {
            let profile = self.microbiome_genotypes.transition_canonical_mask(
                &self.program,
                bacteria,
                old_profile,
                old_mask,
                transition.any_mask,
            );
            self.microbiomes
                .set_mask_profile(person, bacteria, transition.any_mask, profile);
            let prepared_hgt_transition = self.hgt_donor_index.as_ref().and_then(|index| {
                index.prepare_microbiome_transition(person, bacteria, old_mask, transition.any_mask)
            });
            if let Some(prepared) = prepared_hgt_transition {
                let infection_present = self.acquisition_population.is_infected(bacteria, person);
                self.hgt_donor_index
                    .as_mut()
                    .expect("v3 prepared HGT transition lost its donor index")
                    .apply_prepared_microbiome_transition(prepared, infection_present);
            }
        }
        (
            transition.evaluations,
            transition.any_mask.rotate_left((bacteria % 63) as u32),
        )
    }

    fn progress_microbiomes(
        &mut self,
        timestep: u64,
        seed: u64,
        clearance_prefetch_distance: usize,
    ) -> (u64, u64, u64, u64, u64, u64) {
        let mut clearances = 0u64;
        let mut clearance_due_entries = 0u64;
        let mut clearance_absent_entries = 0u64;
        let mut clearance_superseded_entries = 0u64;
        let mut mechanism_evaluations = 0u64;
        let mut checksum = 0x6A09_E667_F3BC_C909u64;
        let bacteria_count = self.program.bacteria_count();

        if self.microbiome_clearance {
            let mut due_pairs = std::mem::take(&mut self.microbiome_due_pairs);
            self.microbiome_clearance_wheel
                .take_due(timestep, &mut due_pairs);
            for due_index in 0..due_pairs.len() {
                let prefetch_index = due_index.saturating_add(clearance_prefetch_distance);
                if clearance_prefetch_distance != 0 && prefetch_index < due_pairs.len() {
                    let future_pair = microbiome_due_pair(due_pairs[prefetch_index]);
                    let (future_person, future_bacteria) =
                        split_microbiome_pair(future_pair, bacteria_count);
                    self.microbiomes
                        .prefetch_clearance_state(future_person, future_bacteria);
                }
                let due_event = due_pairs[due_index];
                let pair = microbiome_due_pair(due_event);
                clearance_due_entries += 1;
                let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
                if !self.microbiomes.contains(person, bacteria) {
                    clearance_absent_entries += 1;
                    continue;
                }
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                let profile = self.microbiomes.profile_if_clearance_due(
                    person,
                    bacteria,
                    timestep.min(u32::MAX as u64) as u32,
                );
                #[cfg(feature = "v3-versioned-pair-events")]
                let profile = self.microbiomes.profile_if_clearance_version(
                    person,
                    bacteria,
                    microbiome_due_version(due_event),
                );
                let Some(profile) = profile else {
                    clearance_superseded_entries += 1;
                    continue;
                };
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                self.daily_summary
                    .record_microbiome_clearance(person, bacteria);
                self.remove_microbiome_record_with_profile(person, bacteria, profile);
                clearances += 1;
                checksum = checksum.rotate_left(11)
                    ^ (self.global_start as u64 + person as u64)
                    ^ (bacteria as u64).rotate_left(37);
            }
            self.microbiome_due_pairs = due_pairs;
        }

        let dynamic_people = self.collect_microbiome_dynamic_people();

        // Drain queued pairs before any consumer reads their stored state, even when a
        // test injects a pair on the fused path. The normal fused path leaves this queue
        // empty. Read the route decision once so repair and scheduling agree on who will
        // install the replacement.
        let fused_new_pair_resistance = fused_new_pair_resistance_enabled();
        let mut new_pairs = std::mem::take(&mut self.microbiome_new_pairs);
        for &pair in new_pairs.iter() {
            let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
            if self.microbiomes.contains(person, bacteria) {
                // The non-fused branch installs its own replacement, so it must leave no
                // dirty mark. In fused mode the deferred drain runs later in this call to
                // `progress_microbiomes`. Marks from dynamic scans and `apply_activity`
                // wait for a later progression pass.
                #[cfg(feature = "v3-versioned-pair-events")]
                let schedule_mode = if fused_new_pair_resistance {
                    MicrobiomeRepairSchedule::DirtyDrainDeferred
                } else {
                    MicrobiomeRepairSchedule::CallerInstallsImmediate
                };
                repair_microbiome_stored_record(
                    &self.program,
                    &mut self.microbiomes,
                    &mut self.microbiome_genotypes,
                    &mut self.hgt_donor_index,
                    &self.acquisition_population,
                    person,
                    bacteria,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    schedule_mode,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_wheel,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_dirty_pairs,
                );
            }
        }
        if !fused_new_pair_resistance {
            for pair in new_pairs.iter().copied() {
                let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                if self.microbiome_person_is_dynamic(person) {
                    self.microbiomes.set_resistance_context(
                        person,
                        bacteria,
                        MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
                    );
                    continue;
                }
                if !self.microbiomes.contains(person, bacteria) {
                    continue;
                }
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                let mask = self.microbiomes.mask(person, bacteria);
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                let context =
                    microbiome_resistance_context(self.treatments.active_generation(person), false);
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                let active_drugs = 0;
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                let hospitalized = false;
                #[cfg(feature = "v3-versioned-pair-events")]
                let active_drugs = self.treatments.active_mask(person);
                #[cfg(feature = "v3-versioned-pair-events")]
                let hospitalized = self.care_population.is_hospitalized(person);
                let event_seed = microbiome_resistance_event_seed(
                    seed,
                    timestep,
                    self.global_start + person,
                    bacteria,
                );
                #[cfg(feature = "v3-versioned-pair-events")]
                let event_seed = if self.microbiome_person_is_dynamic(person) {
                    event_seed ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM
                } else {
                    event_seed
                };
                let due = self
                    .resistance_program
                    .schedule_microbiome_transition_on_or_after(
                        bacteria,
                        mask,
                        active_drugs,
                        hospitalized,
                        timestep,
                        event_seed,
                    );
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                self.microbiomes
                    .set_resistance_context(person, bacteria, context);
                self.schedule_microbiome_resistance(person, bacteria, due, timestep);
            }
        }
        new_pairs.clear();
        self.microbiome_new_pairs = new_pairs;

        let mut previous_dynamic = std::mem::take(&mut self.microbiome_dynamic_people);
        #[cfg(feature = "v3-versioned-pair-events")]
        {
            self.reschedule_versioned_context_changes(
                &dynamic_people,
                &previous_dynamic,
                timestep,
                seed,
            );
            self.reschedule_versioned_dirty_pairs(timestep, seed);
        }

        #[cfg(not(feature = "v3-versioned-pair-events"))]
        {
            let mut resistance_due_pairs =
                std::mem::take(&mut self.microbiome_resistance_due_pairs);
            self.microbiome_resistance_wheel
                .take_due(timestep, &mut resistance_due_pairs);
            for due_event in resistance_due_pairs.iter().copied() {
                let pair = microbiome_due_pair(due_event);
                let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
                if self.microbiome_person_is_dynamic(person) {
                    continue;
                }
                if !self.microbiomes.contains(person, bacteria) {
                    continue;
                }
                if self.microbiomes.reversion_due(person, bacteria) as u64 != timestep {
                    continue;
                }
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                let (evaluations, event_checksum) = self.progress_microbiome_resistance_record(
                    bacteria, person, timestep, seed, 0, false, true,
                );
                mechanism_evaluations = mechanism_evaluations.wrapping_add(evaluations);
                checksum ^= event_checksum;
            }
            self.microbiome_resistance_due_pairs = resistance_due_pairs;
        }

        let mut exposures = std::mem::take(&mut self.microbiome_progression_exposure_scratch);
        let pair_potency_by_drug = self.program.pair_potency_by_drug().as_ptr();
        for (dynamic_index, &person_u32) in dynamic_people.iter().enumerate() {
            if let Some(&future_person) = dynamic_people.get(dynamic_index + 2) {
                self.microbiomes
                    .prefetch_progression_person(future_person as usize);
            }
            let person = person_u32 as usize;
            let active_drugs = self.treatments.active_mask(person);
            exposures.clear();
            if active_drugs != 0 {
                exposures.extend(
                    self.treatments
                        .activity_exposures_for_person(person)
                        .iter()
                        .filter(|exposure| exposure.level > 0.1)
                        .map(|exposure| MicrobiomeProgressionExposure {
                            level: exposure.level,
                            potency_base: (exposure.drug as usize * bacteria_count) as u32,
                            drug: exposure.drug as u8,
                        }),
                );
            }
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            let hospitalized = self.care_population.is_hospitalized(person);
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            let treatment_generation = self.treatments.active_generation(person);
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                // Repair the stored mask before reading it for activity or scheduling.
                // Valid records pass through unchanged.
                repair_microbiome_stored_record(
                    &self.program,
                    &mut self.microbiomes,
                    &mut self.microbiome_genotypes,
                    &mut self.hgt_donor_index,
                    &self.acquisition_population,
                    person,
                    bacteria,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    MicrobiomeRepairSchedule::DirtyDrainDeferred,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_wheel,
                    #[cfg(feature = "v3-versioned-pair-events")]
                    &mut self.microbiome_resistance_dirty_pairs,
                );
                let microbiome_mask = self.microbiomes.packed_mask_profile(person, bacteria);
                let antibiotic_log_odds = microbiome_antibiotic_activity_from_exposures(
                    &self.program,
                    pair_potency_by_drug,
                    bacteria,
                    &exposures,
                    microbiome_mask,
                );
                let acquired_day = self.microbiomes.acquired_day(person, bacteria);
                if self.microbiome_clearance
                    && antibiotic_log_odds > 0.0
                    && u64::from(acquired_day) != timestep
                {
                    let correction_probability = treatment_clearance_correction_probability(
                        self.microbiome_clearance_program.base_odds(
                            bacteria,
                            acquired_day,
                            timestep,
                        ),
                        antibiotic_log_odds,
                    );
                    let draw = splitmix64(
                        seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                            ^ ((self.global_start + person) as u64)
                                .wrapping_mul(0xD1B5_4A32_D192_ED03)
                            ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                            ^ 0x3C6E_F372_FE94_F82B,
                    );
                    checksum = checksum.rotate_left(11)
                        ^ correction_probability.to_bits()
                        ^ (person as u64).rotate_left((bacteria % 63) as u32);
                    if unit_f64(draw) < correction_probability {
                        self.daily_summary
                            .record_microbiome_clearance(person, bacteria);
                        self.remove_microbiome_record(person, bacteria);
                        clearances += 1;
                        continue;
                    }
                }
                #[cfg(not(feature = "v3-versioned-pair-events"))]
                {
                    let context = microbiome_resistance_context(treatment_generation, hospitalized);
                    let (due, old_context) = self.microbiomes.resistance_schedule(person, bacteria);
                    if old_context == context
                        && (due == MICROBIOME_REVERSION_UNSCHEDULED || u64::from(due) > timestep)
                    {
                        continue;
                    }
                    let (evaluations, event_checksum) = self.progress_microbiome_resistance_record(
                        bacteria,
                        person,
                        timestep,
                        seed,
                        active_drugs,
                        hospitalized,
                        false,
                    );
                    mechanism_evaluations = mechanism_evaluations.wrapping_add(evaluations);
                    checksum ^= event_checksum;
                }
            }
        }

        #[cfg(feature = "v3-versioned-pair-events")]
        {
            let mut resistance_due_events =
                std::mem::take(&mut self.microbiome_resistance_due_pairs);
            self.microbiome_resistance_wheel
                .take_due(timestep, &mut resistance_due_events);
            for due_event in resistance_due_events.iter().copied() {
                let pair = microbiome_due_pair(due_event);
                let (person, bacteria) = split_microbiome_pair(pair, bacteria_count);
                if !self.microbiomes.contains(person, bacteria)
                    || !self.microbiomes.resistance_version_matches(
                        person,
                        bacteria,
                        microbiome_due_version(due_event),
                    )
                {
                    continue;
                }
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                let active_drugs = self.treatments.active_mask(person);
                let hospitalized = self.care_population.is_hospitalized(person);
                let (evaluations, event_checksum) = self.progress_microbiome_resistance_record(
                    bacteria,
                    person,
                    timestep,
                    seed,
                    active_drugs,
                    hospitalized,
                    true,
                );
                mechanism_evaluations = mechanism_evaluations.wrapping_add(evaluations);
                checksum ^= event_checksum;
            }
            self.microbiome_resistance_due_pairs = resistance_due_events;
        }

        #[cfg(not(feature = "v3-versioned-pair-events"))]
        for &person_u32 in &previous_dynamic {
            let person = person_u32 as usize;
            if self.microbiome_person_is_dynamic(person) {
                continue;
            }
            let mut bacteria_mask = self.microbiomes.bacteria_mask(person);
            while bacteria_mask != 0 {
                let bacteria = bacteria_mask.trailing_zeros() as usize;
                bacteria_mask &= bacteria_mask - 1;
                if self.infection_episode_blocks_carriage(person, bacteria) {
                    continue;
                }
                self.microbiomes.set_resistance_context(
                    person,
                    bacteria,
                    MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
                );
                let (evaluations, event_checksum) = self.progress_microbiome_resistance_record(
                    bacteria, person, timestep, seed, 0, false, true,
                );
                mechanism_evaluations = mechanism_evaluations.wrapping_add(evaluations);
                checksum ^= event_checksum;
            }
        }
        previous_dynamic.clear();
        self.microbiome_dynamic_scratch = previous_dynamic;
        self.microbiome_dynamic_people = dynamic_people;
        self.microbiome_progression_exposure_scratch = exposures;
        (
            clearances,
            mechanism_evaluations,
            checksum,
            clearance_due_entries,
            clearance_absent_entries,
            clearance_superseded_entries,
        )
    }

    /// Retire `infection_idx` on physical clearance, steady-state replacement or death. A
    /// positive lingering record remains owned and blocks reacquisition. Remove its
    /// stock, counter, membership and scheduled-state contributions at retirement. The
    /// caller handles subsequent context and HGT classification, `infection_present` and
    /// whether to deactivate the mechanism tracker. A steady-state replacement reuses the
    /// same mask and can keep it active.
    ///
    /// Crossing into the positive lingering band keeps the physical record. See
    /// `strip_infection_clinical_state` for the separate clinical and diagnostic cleanup.
    fn remove_infection_record(
        &mut self,
        bacteria_idx: usize,
        infection_idx: usize,
        deactivate_tracker: bool,
    ) -> RetiredInfection {
        let infection = &mut self.infections[bacteria_idx];
        let cleared_person = infection.person[infection_idx] as usize;
        let cleared_was_carrier = self.microbiomes.contains(cleared_person, bacteria_idx);
        let cleared_microbiome_mask = if self.hgt_donor_index.is_some() && cleared_was_carrier {
            self.microbiomes.mask(cleared_person, bacteria_idx)
        } else {
            0
        };
        let cleared_syndrome = infection.syndrome[infection_idx] as usize;
        let cleared_any_mask = infection.any_mask[infection_idx];
        // Classify the cleared record from its final state to reverse the correct stock
        // updates. Only above-epsilon records count under `13e99a3`.
        let cleared_context_class = classify_infection_context(
            infection,
            infection_idx,
            self.care_population.is_hospitalized(cleared_person),
        );
        debug_assert_eq!(
            cleared_context_class.carrier, cleared_was_carrier,
            "v3 infection carrier flag diverged at retirement"
        );
        let stream = infection.stream[infection_idx];
        let majority_mask = infection.majority_mask[infection_idx];
        let baseline_change = infection.baseline_change[infection_idx];
        let response_multiplier = infection.response_multiplier[infection_idx];
        let clearance_base_log_odds = infection.clearance_base_log_odds[infection_idx];
        let hospital_acquired =
            infection.clinical_flags[infection_idx] & INFECTION_HOSPITAL_ACQUIRED != 0;
        // The mechanism tracker counts active records only. A lingering record already
        // left the tracker at the threshold crossing.
        if deactivate_tracker && cleared_context_class.above_eps {
            self.infection_mechanism_tracker
                .deactivate(bacteria_idx, cleared_any_mask);
        }
        let (profile, clinical_flags, diagnostic_slot, person_link, moved_person_link) =
            infection.swap_remove(infection_idx);
        // Read the stored-resistance status before releasing the genotype reference.
        let stored_positive = self
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria_idx, profile);
        let removed = self.person_infections.remove(person_link);
        debug_assert_eq!(removed.person, cleared_person as u32);
        debug_assert_eq!(removed.bacteria as usize, bacteria_idx);
        if let Some(moved_person_link) = moved_person_link {
            self.person_infections
                .update_record(moved_person_link, infection_idx);
        }
        let cleared_profile_context = InfectionProfileContext {
            hospital_acquired,
            hospitalized: self.care_population.is_hospitalized(cleared_person),
        };
        // Release an active genotype reference for an above-epsilon record. A lingering
        // record still owns its physical profile but left the active observations at the
        // downward crossing. Release its retained reference instead.
        if cleared_context_class.above_eps {
            self.infection_genotypes.deactivate_with_context(
                bacteria_idx,
                profile,
                cleared_profile_context,
            );
        } else {
            self.infection_genotypes
                .release_profile(bacteria_idx, profile);
        }
        if diagnostic_slot != NO_DIAGNOSTIC_SLOT {
            decrement_u8(&mut self.identified_infections_by_person[cleared_person]);
            if self.collect_testing_summary {
                #[cfg(any(test, debug_assertions))]
                {
                    debug_assert_ne!(self.identified_records_by_bacteria[bacteria_idx], 0);
                    self.identified_records_by_bacteria[bacteria_idx] -= 1;
                }
                self.daily_summary_exchange.decrement_testing_stock(
                    self.worker_id,
                    DailyTestingField::IdentifiedInfections,
                    bacteria_idx,
                );
                // Only a completed panel was ever counted as result-ready;
                // an initiated-but-incomplete slot has nothing to release.
                if self.diagnostics.result_profile(diagnostic_slot).is_valid() {
                    #[cfg(any(test, debug_assertions))]
                    {
                        debug_assert_ne!(
                            self.resistance_tested_records_by_bacteria[bacteria_idx],
                            0
                        );
                        self.resistance_tested_records_by_bacteria[bacteria_idx] -= 1;
                    }
                    self.daily_summary_exchange.decrement_testing_stock(
                        self.worker_id,
                        DailyTestingField::ResistanceTestedInfections,
                        bacteria_idx,
                    );
                }
            }
            let result_profile = self.diagnostics.release(diagnostic_slot);
            if result_profile.is_valid() {
                self.infection_genotypes
                    .release_profile(bacteria_idx, result_profile);
            }
        }
        if clinical_flags & INFECTION_CLINICAL_SYMPTOMATIC != 0 {
            decrement_person_count(
                &mut self.symptomatic_infections_by_person[cleared_person],
                &mut self.symptomatic_people,
            );
            self.symptomatic_records_by_bacteria[bacteria_idx] -= 1;
        }
        if clinical_flags & INFECTION_CLINICAL_SEPSIS != 0 {
            decrement_person_count(
                &mut self.sepsis_infections_by_person[cleared_person],
                &mut self.sepsis_people,
            );
            self.sepsis_records_by_bacteria[bacteria_idx] -= 1;
        }
        if clinical_flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0 {
            decrement_u8(&mut self.severe_symptomatic_infections_by_person[cleared_person]);
        }
        if clinical_flags & INFECTION_SERIOUS_RESISTANCE != 0 {
            decrement_u8(&mut self.serious_resistance_infections_by_person[cleared_person]);
        }
        if self.hospitalization {
            self.mark_care_dirty(cleared_person);
        }
        self.mark_treatment_context_dirty(cleared_person);
        RetiredInfection {
            person: cleared_person,
            stream,
            any_mask: cleared_any_mask,
            majority_mask,
            was_carrier: cleared_was_carrier,
            microbiome_mask: cleared_microbiome_mask,
            syndrome: cleared_syndrome,
            baseline_change,
            response_multiplier,
            clearance_base_log_odds,
            hospital_acquired,
            hospitalized: cleared_profile_context.hospitalized,
            context_class: cleared_context_class,
            stored_positive,
        }
    }

    /// Strip active diagnostic, symptom, severe-symptom and resistance
    /// memberships on a positive lingering down-cross. Physical ownership,
    /// profile references and burden remain. Sepsis alone is carried through
    /// this day's later testing and stocks, and the next hospital stage,
    /// then cleared by the sparse onset-stage queue. Canonical physical
    /// removal still clears all memberships immediately. An ordinary rebound
    /// happens after the next onset stage and must earn sepsis again.
    fn strip_infection_clinical_state(&mut self, bacteria_idx: usize, infection_idx: usize) {
        let person = self.infections[bacteria_idx].person[infection_idx] as usize;
        let diagnostic_slot = self.infections[bacteria_idx].diagnostic_slot[infection_idx];
        if diagnostic_slot != NO_DIAGNOSTIC_SLOT {
            self.infections[bacteria_idx].diagnostic_slot[infection_idx] = NO_DIAGNOSTIC_SLOT;
            decrement_u8(&mut self.identified_infections_by_person[person]);
            if self.collect_testing_summary {
                #[cfg(any(test, debug_assertions))]
                {
                    debug_assert_ne!(self.identified_records_by_bacteria[bacteria_idx], 0);
                    self.identified_records_by_bacteria[bacteria_idx] -= 1;
                }
                self.daily_summary_exchange.decrement_testing_stock(
                    self.worker_id,
                    DailyTestingField::IdentifiedInfections,
                    bacteria_idx,
                );
                // Only a completed panel was ever counted as result-ready;
                // an initiated-but-incomplete slot has nothing to release.
                if self.diagnostics.result_profile(diagnostic_slot).is_valid() {
                    #[cfg(any(test, debug_assertions))]
                    {
                        debug_assert_ne!(
                            self.resistance_tested_records_by_bacteria[bacteria_idx],
                            0
                        );
                        self.resistance_tested_records_by_bacteria[bacteria_idx] -= 1;
                    }
                    self.daily_summary_exchange.decrement_testing_stock(
                        self.worker_id,
                        DailyTestingField::ResistanceTestedInfections,
                        bacteria_idx,
                    );
                }
            }
            let result_profile = self.diagnostics.release(diagnostic_slot);
            if result_profile.is_valid() {
                self.infection_genotypes
                    .release_profile(bacteria_idx, result_profile);
            }
        }
        let clinical_flags = self.infections[bacteria_idx].clinical_flags[infection_idx];
        if clinical_flags & INFECTION_CLINICAL_SYMPTOMATIC != 0 {
            decrement_person_count(
                &mut self.symptomatic_infections_by_person[person],
                &mut self.symptomatic_people,
            );
            self.symptomatic_records_by_bacteria[bacteria_idx] -= 1;
        }
        if clinical_flags & INFECTION_CLINICAL_SEPSIS != 0 {
            self.pending_lingering_sepsis_clears
                .push((person, bacteria_idx));
        }
        if clinical_flags & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC != 0 {
            decrement_u8(&mut self.severe_symptomatic_infections_by_person[person]);
        }
        if clinical_flags & INFECTION_SERIOUS_RESISTANCE != 0 {
            decrement_u8(&mut self.serious_resistance_infections_by_person[person]);
        }
        // The result-ready flag must also clear: the diagnostic slot that
        // published it is gone, and a stale flag would suppress the
        // testing route after an ordinary rebound.
        self.infections[bacteria_idx].clinical_flags[infection_idx] &=
            !(INFECTION_CLINICAL_SYMPTOMATIC
                | INFECTION_CLINICAL_SEVERE_SYMPTOMATIC
                | INFECTION_SERIOUS_RESISTANCE
                | INFECTION_RESISTANCE_RESULT_READY);
        if self.hospitalization {
            self.mark_care_dirty(person);
        }
        self.mark_treatment_context_dirty(person);
    }

    fn progress_infections(&mut self, timestep: u64, seed: u64) -> InfectionProgressReport {
        let cdi_age_delta = self.age_delta_at(timestep);
        // Only steady-state replacement can schedule a new evaluation here. When enabled,
        // validate the post-infection day before reading testing rates, progressing or
        // retiring records, or changing profiles, counters or indexes. Skip this check
        // when replacement is disabled.
        if self.steady_state_clearance_replacement {
            validate_infection_start_day(
                timestep,
                self.post_infection_evaluations.evaluation_days(),
            );
        }
        let mut clearance_candidates = 0u64;
        let mut immune_clearance_events = 0u64;
        let mut drug_assisted_clearances = 0u64;
        let mut drug_assisted_carriage_clearance_draws = 0u64;
        let mut drug_assisted_carriage_clearances = 0u64;
        let mut symptom_onset_evaluations = 0u64;
        let mut symptom_onsets = 0u64;
        let mut bacterial_test_evaluations = 0u64;
        let mut bacterial_identifications = 0u64;
        let mut resistance_test_evaluations = 0u64;
        let mut resistance_tests_initiated = 0u64;
        let mut resistance_results = self.complete_outstanding_ast(timestep, seed);
        let mut resistance_result_evaluations = resistance_results;
        let mut mechanism_evaluations = 0u64;
        let mut updates = 0u64;
        let mut checksum = 0xA076_1D64_78BD_642Fu64;
        let clinical_progression = self.clinical_progression;
        let testing = self.testing;
        let collect_testing_summary = self.collect_testing_summary;
        let testing_rates = self.testing_program.daily_rates(timestep);
        let default_severe_threshold = self.care_program.severe_symptom_level_threshold();
        let hospitalization = self.hospitalization;
        let clinical_output_day: u32 = timestep
            .try_into()
            .expect("clinical episode output day exceeds u32");
        let clinical_origin_retained = self.daily_summary.enabled();
        // The clearance loop calls `remove_infection_record`, which borrows all of `self`
        // mutably. Keep field borrows inside the record loop, then borrow the fields
        // again in the clearance loop after removal. Only `Copy` values span both loops.
        for bacteria_idx in 0..self.program.bacteria_count() {
            self.clearance_scratch.clear();
            self.down_crossed_scratch.clear();
            debug_assert!(
                self.syndrome_primary_transition_scratch.is_empty(),
                "S81 transition scratch leaked across a bacterium boundary"
            );
            self.syndrome_primary_transition_scratch.clear();
            let included_in_clinical_summary = self
                .program
                .included_in_clinical_population_summary(bacteria_idx);
            let max_level = self.program.bacteria_max_level()[bacteria_idx];
            let infection = &mut self.infections[bacteria_idx];
            let general = infection.course_centre.is_some();
            let sti_kind = sti::kind(bacteria_idx);
            let resolution_level = course::Episode::resolution_level(
                self.clinical_program.onset_threshold(bacteria_idx),
            );
            for infection_idx in 0..infection.len() {
                let episode = &mut infection.course[infection_idx];
                let mut reported_today = false;
                let incident = sti_kind.filter(|_| {
                    sti::in_window(timestep)
                        && timestep.saturating_sub(u64::from(
                            infection.clearance_duration_days[infection_idx],
                        )) >= sti::FIRST
                });
                // Per-record aliases (loop-local so the clearance pop loop
                // can call the whole-`&mut self` canonical removal).
                let worker_id = self.worker_id;
                let daily_summary_exchange = &self.daily_summary_exchange;
                let daily_summary = &mut self.daily_summary;
                let testing_program = &self.testing_program;
                let care_population = &self.care_population;
                let clinical_program = &self.clinical_program;
                let treatments = &self.treatments;
                let clinical_episode_outputs = &mut self.clinical_episode_outputs;
                let diagnostics = &mut self.diagnostics;
                let infection_genotypes = &mut self.infection_genotypes;
                let symptomatic_counts = &mut self.symptomatic_infections_by_person;
                let identified_counts = &mut self.identified_infections_by_person;
                let sepsis_counts = &mut self.sepsis_infections_by_person;
                let serious_resistance_counts = &mut self.serious_resistance_infections_by_person;
                let symptomatic_people = &mut self.symptomatic_people;
                let symptomatic_records_by_bacteria = &mut self.symptomatic_records_by_bacteria;
                #[cfg(any(test, debug_assertions))]
                let identified_records_by_bacteria = &mut self.identified_records_by_bacteria;
                #[cfg(any(test, debug_assertions))]
                let resistance_tested_records_by_bacteria =
                    &mut self.resistance_tested_records_by_bacteria;
                let severe_counts = &mut self.severe_symptomatic_infections_by_person;
                let active_clinical_counts = &mut self.active_clinical_infections_by_person;
                let active_above_eps_counts = &mut self.active_above_eps_infections_by_person;
                let clinically_infected_people = &mut self.clinically_infected_people;
                let care_dirty = &mut self.care_dirty_by_person;
                let care_dirty_people = &mut self.care_dirty_people;
                let treatment_dirty = &mut self.treatment_context_dirty_by_person;
                let treatment_dirty_people = &mut self.treatment_context_dirty_people;

                // With an existing organism identification a subsequent systemic
                // presentation can supply new evidence, even after AST has returned.
                // This is a clinical recognition proxy, not a second identification.
                if general
                    && testing
                    && episode.consulted()
                    && episode.bloodstream_involvement
                    && !episode.bloodstream_involvement_known
                    && infection.diagnostic_slot[infection_idx] != NO_DIAGNOSTIC_SLOT
                    && testing_program.identification_eligible(
                        bacteria_idx,
                        timestep,
                        infection.clearance_duration_days[infection_idx],
                        testing_rates,
                    )
                {
                    let person = infection.person[infection_idx] as usize;
                    let context = testing_context(
                        self.acquisition_population.context(person),
                        self.immunodeficient_by_person[person] != 0,
                        sepsis_counts[person] != 0,
                    );
                    let draw = splitmix64(
                        seed ^ infection.stream[infection_idx]
                            ^ timestep.rotate_left(29)
                            ^ 0xF590_5B76_E153_2B06,
                    );
                    if unit_f64(draw)
                        < testing_program.bacterial_probability(testing_rates, context)
                    {
                        episode.assess_blood_evidence(
                            infection.syndrome[infection_idx],
                            infection.clinical_flags[infection_idx],
                            unit_f64(splitmix64(draw ^ 0x2934_93FE_4A11_5B2E)),
                        );
                        if episode.bloodstream_involvement_known {
                            mark_person_once(person, treatment_dirty, treatment_dirty_people);
                            if hospitalization {
                                mark_person_once(person, care_dirty, care_dirty_people);
                            }
                        }
                    }
                }
                if testing
                    && (infection.clinical_flags[infection_idx] & INFECTION_RESISTANCE_RESULT_READY
                        == 0
                        || !testing_rates.resistance_available)
                {
                    let person = infection.person[infection_idx] as usize;
                    let global_person = self.global_start + person;
                    let mut diagnostic_slot = infection.diagnostic_slot[infection_idx];

                    if diagnostic_slot != NO_DIAGNOSTIC_SLOT && !testing_rates.resistance_available
                    {
                        let result_profile = diagnostics.result_profile(diagnostic_slot);
                        if result_profile.is_valid() {
                            let result_profile = diagnostics.clear_result(diagnostic_slot);
                            infection_genotypes.release_profile(bacteria_idx, result_profile);
                            infection.clinical_flags[infection_idx] &=
                                !INFECTION_RESISTANCE_RESULT_READY;
                            // Current-v1 `ed0243b4` `reset_resistance_test_state`
                            // (rules/mod.rs:5888): losing resistance-testing
                            // availability clears a completed panel, so the
                            // result-ready stock releases it exactly once.
                            if collect_testing_summary {
                                #[cfg(any(test, debug_assertions))]
                                {
                                    debug_assert_ne!(
                                        resistance_tested_records_by_bacteria[bacteria_idx],
                                        0
                                    );
                                    resistance_tested_records_by_bacteria[bacteria_idx] -= 1;
                                }
                                daily_summary_exchange.decrement_testing_stock(
                                    worker_id,
                                    DailyTestingField::ResistanceTestedInfections,
                                    bacteria_idx,
                                );
                            }
                            if infection.clinical_flags[infection_idx]
                                & INFECTION_SERIOUS_RESISTANCE
                                != 0
                            {
                                infection.clinical_flags[infection_idx] &=
                                    !INFECTION_SERIOUS_RESISTANCE;
                                decrement_u8(&mut serious_resistance_counts[person]);
                                if hospitalization {
                                    mark_person_once(person, care_dirty, care_dirty_people);
                                }
                            }
                        }
                    }

                    let testing_opportunity = !general || episode.consulted();
                    if diagnostic_slot == NO_DIAGNOSTIC_SLOT
                        && testing_opportunity
                        && infection.clinical_flags[infection_idx]
                            & (INFECTION_CLINICAL_SYMPTOMATIC | INFECTION_CLINICAL_SEPSIS)
                            != 0
                        && testing_program.identification_eligible(
                            bacteria_idx,
                            timestep,
                            infection.clearance_duration_days[infection_idx],
                            testing_rates,
                        )
                    {
                        bacterial_test_evaluations += 1;
                        let context = testing_context(
                            self.acquisition_population.context(person),
                            self.immunodeficient_by_person[person] != 0,
                            sepsis_counts[person] != 0,
                        );
                        let probability =
                            testing_program.bacterial_probability(testing_rates, context);
                        #[cfg(test)]
                        self.sepsis_testing_observations.push((
                            timestep,
                            global_person,
                            bacteria_idx,
                            false,
                            context.has_sepsis,
                            probability,
                        ));
                        let draw = splitmix64(
                            seed ^ timestep.wrapping_mul(0x243F_6A88_85A3_08D3)
                                ^ (global_person as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                                ^ (bacteria_idx as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                                ^ 0x1319_8A2E_0370_7344,
                        );
                        checksum ^= probability.to_bits().rotate_left(19) ^ draw.rotate_left(7);
                        if unit_f64(draw) < probability {
                            if let Some(k) = incident {
                                self.sti_summary.0[k][3] += 1;
                            }
                            diagnostic_slot = diagnostics.allocate();
                            if episode.observed.diagnosis.panel == pathways::Panel::Unidentified {
                                episode.observed.diagnosis.panel = pathways::Panel::Identified;
                            }
                            infection.diagnostic_slot[infection_idx] = diagnostic_slot;
                            identified_counts[person] = identified_counts[person].saturating_add(1);
                            if collect_testing_summary {
                                #[cfg(any(test, debug_assertions))]
                                {
                                    identified_records_by_bacteria[bacteria_idx] += 1;
                                }
                                daily_summary_exchange.increment_testing_stock(
                                    worker_id,
                                    DailyTestingField::IdentifiedInfections,
                                    bacteria_idx,
                                );
                            }
                            mark_person_once(person, treatment_dirty, treatment_dirty_people);
                            if general {
                                episode.review_due = true;
                                episode.assess_blood_evidence(
                                    infection.syndrome[infection_idx],
                                    infection.clinical_flags[infection_idx],
                                    unit_f64(splitmix64(draw ^ 0x2934_93FE_4A11_5B2E)),
                                );
                            }
                            if hospitalization && episode.bloodstream_involvement_known {
                                mark_person_once(person, care_dirty, care_dirty_people);
                            }
                            bacterial_identifications += 1;
                        }
                    }

                    if diagnostic_slot != NO_DIAGNOSTIC_SLOT
                        && testing_rates.resistance_available
                        && infection.clinical_flags[infection_idx]
                            & INFECTION_RESISTANCE_RESULT_READY
                            == 0
                    {
                        let mut initiated_day = diagnostics.initiated_day(diagnostic_slot);
                        // A pending sample may complete without another consultation.
                        if initiated_day == NO_DIAGNOSTIC_DAY
                            && testing_opportunity
                            && sti_kind
                                .is_none_or(|k| sti::ast_access(k, infection.stream[infection_idx]))
                        {
                            resistance_test_evaluations += 1;
                            let context = testing_context(
                                self.acquisition_population.context(person),
                                self.immunodeficient_by_person[person] != 0,
                                sepsis_counts[person] != 0,
                            );
                            let probability =
                                testing_program.resistance_probability(testing_rates, context);
                            #[cfg(test)]
                            self.sepsis_testing_observations.push((
                                timestep,
                                global_person,
                                bacteria_idx,
                                true,
                                context.has_sepsis,
                                probability,
                            ));
                            let draw = splitmix64(
                                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                                    ^ (global_person as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                                    ^ (bacteria_idx as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                                    ^ 0x3C6E_F372_FE94_F82B,
                            );
                            checksum ^=
                                probability.to_bits().rotate_right(13) ^ draw.rotate_right(11);
                            if unit_f64(draw) < probability {
                                initiated_day = timestep.min(u32::MAX as u64) as u32;
                                // Freeze the ordered specimen. The pending profile is
                                // invisible to prescribing until the panel is due.
                                let sample = infection.profile[infection_idx];
                                infection_genotypes.retain_profile(bacteria_idx, sample);
                                diagnostics.order_ast(diagnostic_slot, initiated_day, sample);
                                // Episode history survives changes to the live diagnostic slot.
                                let first_order =
                                    episode.observed.diagnosis.panel == pathways::Panel::Identified;
                                if first_order && daily_summary.enabled() {
                                    // Use the order date even if acquisition predates the window.
                                    // The draw is keyed by the scheduled report day, including for
                                    // patients who die before the real panel can be delivered.
                                    self.case_fatality.observe_order(
                                        timestep,
                                        person as u32,
                                        bacteria_idx,
                                        testing_program,
                                        || {
                                            let due =
                                                testing_program.scheduled_result_day(initiated_day);
                                            let errors = testing_program.result_error_mask(
                                                seed,
                                                due,
                                                global_person,
                                                bacteria_idx,
                                            );
                                            (
                                                infection_genotypes.profile(bacteria_idx, sample),
                                                errors,
                                            )
                                        },
                                        &mut self.pathway_summary.2,
                                    );
                                }
                                if first_order {
                                    episode.observed.diagnosis.panel = pathways::Panel::Ordered;
                                }
                                // Official v1 `ed0243b4`: initiation alone does
                                // not publish; the result-ready stock moves
                                // only when the panel completes.
                                resistance_tests_initiated += 1;
                            }
                        }

                        if initiated_day != NO_DIAGNOSTIC_DAY
                            && !diagnostics.result_profile(diagnostic_slot).is_valid()
                            && testing_program.result_due(initiated_day, timestep)
                        {
                            resistance_result_evaluations += 1;
                            let error_mask = testing_program.result_error_mask(
                                seed,
                                timestep,
                                global_person,
                                bacteria_idx,
                            );
                            let profile_id = diagnostics.take_sample(diagnostic_slot);
                            debug_assert!(profile_id.is_valid());
                            let (has_positive, has_serious_resistance) = {
                                let profile = infection_genotypes.profile(bacteria_idx, profile_id);
                                (
                                    testing_program.result_has_positive(profile, error_mask),
                                    testing_program.result_has_serious_resistance(
                                        bacteria_idx,
                                        profile,
                                        error_mask,
                                    ),
                                )
                            };
                            checksum ^= error_mask.rotate_left(23)
                                ^ profile_id.as_u32() as u64
                                ^ u64::from(has_positive).rotate_left(41);
                            // Official v1 `ed0243b4`
                            // `complete_resistance_test_if_ready`: the panel
                            // completes once the configured result delay has
                            // elapsed, always — the error model perturbs
                            // reported values, but readiness, not positivity,
                            // completes and publishes the result exactly once.
                            if general && episode.treatment_drugs != 0 {
                                self.ast_followup.reported(
                                    late_ast::CourseAtReport::new(
                                        person,
                                        bacteria_idx,
                                        infection.stream[infection_idx],
                                        clinical_output_day,
                                        episode.treatment_drugs,
                                    ),
                                    infection_genotypes.profile(bacteria_idx, profile_id),
                                    error_mask,
                                    testing_program,
                                );
                            }
                            if let Some(k) = incident {
                                self.sti_summary.0[k][4] += 1;
                            }
                            diagnostics.set_result(diagnostic_slot, profile_id, error_mask);
                            reported_today = true;
                            infection.clinical_flags[infection_idx] |=
                                INFECTION_RESISTANCE_RESULT_READY;
                            if collect_testing_summary {
                                #[cfg(any(test, debug_assertions))]
                                {
                                    resistance_tested_records_by_bacteria[bacteria_idx] += 1;
                                }
                                daily_summary_exchange.increment_testing_stock(
                                    worker_id,
                                    DailyTestingField::ResistanceTestedInfections,
                                    bacteria_idx,
                                );
                            }
                            if general {
                                episode.review_due = true;
                            }
                            resistance_results += 1;
                            if has_serious_resistance {
                                infection.clinical_flags[infection_idx] |=
                                    INFECTION_SERIOUS_RESISTANCE;
                                serious_resistance_counts[person] =
                                    serious_resistance_counts[person].saturating_add(1);
                                if hospitalization {
                                    mark_person_once(person, care_dirty, care_dirty_people);
                                }
                            }
                        }
                    }
                }

                let bone_joint = general && infection.syndrome[infection_idx] == bone::SITE;
                let was_controlled = episode.immune_controlled;
                let hazard = if self.immune_clearance && bone_joint && was_controlled {
                    bone::RESIDUAL_CLEARANCE
                } else if self.immune_clearance {
                    let usual = if bone_joint {
                        bone::control_hazard(
                            infection.clearance_base_log_odds[infection_idx],
                            infection.level[infection_idx],
                            infection.clearance_duration_days[infection_idx],
                            self.program.clearance_level_log_odds_per_unit(),
                        )
                    } else {
                        clearance_hazard(
                            infection.clearance_base_log_odds[infection_idx],
                            infection.level[infection_idx],
                            infection.clearance_duration_days[infection_idx],
                            self.program.clearance_level_log_odds_per_unit(),
                        )
                    };
                    if let Some(k) = sti_kind {
                        sti::clearance(k)
                    } else if general {
                        episode.immune_probability(
                            usual,
                            infection.clearance_duration_days[infection_idx],
                        )
                    } else {
                        usual
                    }
                } else {
                    0.0
                };
                let global_person = self.global_start + infection.person[infection_idx] as usize;
                let draw = splitmix64(
                    seed ^ (global_person as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                        ^ (bacteria_idx as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9)
                        ^ 0x2C2E_BA6A_E10A_6101,
                );
                let uniform = ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                let immune_event = hazard > 0.0 && uniform < hazard;

                // Official v1 `ed0243b4` performs majority fitness-cost
                // reversion at D18 for every resident infection, after D17
                // testing and the clearance-hazard draw but before level
                // progression and D19 HGT. This must not share the D16
                // activity-eligibility gate: a fresh/reacquired record defers
                // activity until tomorrow, yet its incoming majority mask is
                // still eligible for same-day D18 demotion.
                // BL-03R (revised rule E3): D18 reversion blocking requires
                // an applicable drug whose infection-site pressure meets the
                // selection gate; raw positive level alone no longer blocks.
                let site_pressure_drugs = site_pressure_drug_mask(
                    &self.resistance_program,
                    &self.program,
                    bacteria_idx,
                    infection.syndrome[infection_idx] as usize,
                    self.treatment_program.initial_levels(),
                    self.treatments
                        .activity_exposures_for_person(infection.person[infection_idx] as usize)
                        .iter()
                        .filter(|exposure| {
                            exposure.level > 0.0
                                && treatments.reaches_infection(
                                    infection.person[infection_idx] as usize,
                                    bacteria_idx,
                                    exposure.drug as usize,
                                )
                        })
                        .map(|exposure| (exposure.drug as usize, exposure.level)),
                );
                let reversion = self.resistance_program.infection_reversion_transition(
                    bacteria_idx,
                    infection.any_mask[infection_idx],
                    infection.majority_mask[infection_idx],
                    site_pressure_drugs,
                    care_population.is_hospitalized(infection.person[infection_idx] as usize),
                    infection_resistance_event_seed(seed, timestep, global_person, bacteria_idx),
                );
                mechanism_evaluations = mechanism_evaluations.wrapping_add(reversion.evaluations);
                infection.majority_mask[infection_idx] = reversion.majority_mask;

                let previous_level = infection.level[infection_idx];
                let mut next = infection_level_step(
                    previous_level,
                    if episode.immune_controlled {
                        0.0
                    } else {
                        infection.baseline_change[infection_idx]
                    },
                    infection.antibiotic_effect[infection_idx],
                    infection.response_multiplier[infection_idx],
                    max_level,
                );
                // First immune control can leave the same positive record in place.
                // Only final clearance releases diagnostics, carriage and episode ownership.
                let before_immune = next;
                let immune_clearance = if sti_kind.is_some() {
                    // The acute phase may settle before microbiological clearance.
                    // The independent spontaneous clearance clock also runs on quiet days.
                    let elapsed = infection.clearance_duration_days[infection_idx];
                    let presented = episode.most_recent_symptom_onset_day != u32::MAX;
                    if self.immune_clearance
                        && !episode.immune_controlled
                        && ((presented
                            && unit_f64(splitmix64(draw ^ 0xA897_53BB_3F28_AE22))
                                < clearance_hazard(
                                    infection.clearance_base_log_odds[infection_idx],
                                    previous_level,
                                    elapsed,
                                    self.program.clearance_level_log_odds_per_unit(),
                                ))
                            || (!presented && elapsed >= sti::PRESENTATION_WINDOW)
                            || (presented && next <= resolution_level))
                    {
                        episode.immune_controlled = true;
                        next = next.min(resolution_level);
                    }
                    if next <= INFECTION_EPS {
                        next = 0.0;
                    }
                    immune_event
                } else {
                    immune_event && (!general || episode.immune_event(&mut next, resolution_level))
                };
                if bone_joint
                    && was_controlled
                    && self.immune_clearance
                    && !immune_clearance
                    && next > INFECTION_EPS
                    && uniform < bone::RESIDUAL_CLEARANCE + bone::LOSS_OF_CONTROL
                {
                    // Competing outcomes from one daily draw. Growth can resume
                    // tomorrow. Never restore a cleared infection or force symptoms.
                    episode.immune_controlled = false;
                }
                infection.level[infection_idx] = next;
                let clears = next <= 0.0 || immune_clearance;
                // Use the same active-infection boundary as the detached
                // specimen. Only a completed report counts as a result.
                let leaving = clears || next <= INFECTION_EPS;
                if reported_today {
                    episode.observed.diagnosis.report(leaving);
                }
                let diagnostic_site = if general
                    && leaving
                    && episode.observed.entry != pathways::Entry::Outside
                    && episode.has_sought_medical_attention
                    && episode.observed.diagnosis.panel == pathways::Panel::Ordered
                {
                    episode.observed.diagnosis.panel = pathways::Panel::Detached;
                    Some(infection.syndrome[infection_idx])
                } else {
                    None
                };
                if general && !clears {
                    let blood_draw = splitmix64(
                        seed ^ infection.stream[infection_idx]
                            ^ timestep.wrapping_mul(0xF12C_B01A_87C5_47AB)
                            ^ 0x91C6_D92C_67B4_2D8B,
                    );
                    if sti_kind.is_none() || episode.bloodstream_involvement {
                        episode.update_blood(
                            bacteria_idx,
                            infection.syndrome[infection_idx],
                            next,
                            unit_f64(blood_draw),
                        );
                    }
                }
                // EQ-01 P3 G1: upstream `775ab76` classifies a retiring
                // positive episode as drug-assisted when no immune event
                // occurred and the adjusted drug effect of this update exceeds
                // 1e-6 (`src/rules/mod.rs:6526-6560`); the flag travels with
                // the clearance candidate to the carriage step below.
                let drug_assisted = clears
                    && infection_clearance_is_drug_assisted(
                        previous_level,
                        next,
                        immune_clearance,
                        infection.antibiotic_effect[infection_idx],
                        infection.response_multiplier[infection_idx],
                    );
                if daily_summary.enabled() {
                    // S21 counts only non-death physical infection
                    // resolutions. Current upstream counts a resolution for
                    // every retiring positive episode (`old_level > 0.0`,
                    // `UCL/amr` 2e75f430), including a fading record that
                    // finally reaches zero or hits immune clearance.
                    if clears && previous_level > 0.0 {
                        daily_summary.add_bacteria(
                            DailyBacteriaCount::InfectionResolutions,
                            bacteria_idx,
                            1,
                        );
                    }
                    // B09 observes surviving post-rule infections, excludes
                    // H. pylori through the compiled clinical-scope policy,
                    // and applies strict >10/>21 thresholds per person.
                    if !clears && next > INFECTION_EPS && included_in_clinical_summary {
                        let start_day = infection_start_day_from_activity_eligibility(
                            infection.resistance_activity_eligible_day[infection_idx],
                        );
                        daily_summary.record_long_infection(
                            infection.person[infection_idx] as usize,
                            timestep.saturating_sub(u64::from(start_day)),
                        );
                    }
                }
                // Under `13e99a3`, count records only while the level is strictly above
                // `INFECTION_EPS`. Move the entire context classification on either
                // crossing. The crossing determines membership, so force the
                // above-epsilon gate and read the remaining dimensions from current
                // state.
                //
                // When a record falls into the lingering band without clearing, queue it
                // for clinical and diagnostic cleanup. After a rebound it can regain
                // clinical state only through the ordinary rules.
                if (previous_level > INFECTION_EPS) != (next > INFECTION_EPS) {
                    let mut context_class = classify_infection_context(
                        infection,
                        infection_idx,
                        care_population.is_hospitalized(infection.person[infection_idx] as usize),
                    );
                    context_class.above_eps = true;
                    adjust_infection_context_stocks(
                        daily_summary_exchange,
                        self.worker_id,
                        bacteria_idx,
                        context_class,
                        next > INFECTION_EPS,
                    );
                    // `TotalCurrentlyInfected` and the infected-initiation output follow
                    // `total_currently_infected`. Count a person only when at least one
                    // clinical-scope record is strictly above `INFECTION_EPS`. Update
                    // these counts at the crossing alongside context stocks.
                    // `active_infections_by_person` still tracks physical occupancy.
                    if included_in_clinical_summary {
                        let person = infection.person[infection_idx] as usize;
                        if next > INFECTION_EPS {
                            increment_person_count(
                                &mut active_clinical_counts[person],
                                clinically_infected_people,
                            );
                        } else {
                            decrement_person_count(
                                &mut active_clinical_counts[person],
                                clinically_infected_people,
                            );
                        }
                    }
                    // Every modelled bacterium contributes to the above-threshold count
                    // used for discharge and the H. pylori sepsis rule. Update it at
                    // every strict crossing.
                    {
                        let person = infection.person[infection_idx] as usize;
                        if next > INFECTION_EPS {
                            active_above_eps_counts[person] =
                                active_above_eps_counts[person].saturating_add(1);
                        } else {
                            decrement_u8(&mut active_above_eps_counts[person]);
                        }
                    }
                    // Update S60/S69/B13 at the same crossing using the current treatment
                    // mask. Borrow only the affected fields because this loop already
                    // borrows other shard fields.
                    {
                        let person = infection.person[infection_idx] as usize;
                        let mask = self.treatments.current_mask(person);
                        let stored_resistance_positive =
                            self.infection_genotypes.profile_has_any_stored_positive(
                                bacteria_idx,
                                infection.profile[infection_idx],
                            );
                        if next > INFECTION_EPS {
                            current_state::infection_activated(
                                daily_summary_exchange,
                                &mut self.current_state,
                                self.worker_id,
                                person,
                                bacteria_idx,
                                infection.syndrome[infection_idx] as usize,
                                included_in_clinical_summary,
                                stored_resistance_positive,
                                mask,
                                self.program.drug_count(),
                            );
                        } else {
                            current_state::infection_deactivated(
                                daily_summary_exchange,
                                &mut self.current_state,
                                self.worker_id,
                                person,
                                bacteria_idx,
                                infection.syndrome[infection_idx] as usize,
                                included_in_clinical_summary,
                                stored_resistance_positive,
                                mask,
                                self.program.drug_count(),
                            );
                        }
                        self.syndrome_primary_transition_scratch.push(
                            pack_syndrome_primary_transition(
                                person,
                                bacteria_idx,
                                infection.syndrome[infection_idx] as usize,
                                next > INFECTION_EPS,
                            ),
                        );
                        #[cfg(test)]
                        {
                            self.syndrome_primary_transition_len_high_water_for_test = self
                                .syndrome_primary_transition_len_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.len());
                            self.syndrome_primary_transition_capacity_high_water_for_test = self
                                .syndrome_primary_transition_capacity_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.capacity());
                        }
                    }
                    // At a downward crossing, move the active genotype reference to
                    // retained storage and remove mechanism observations while keeping
                    // the profile alive. On rebound, restore active membership using the
                    // current mask and context.
                    {
                        let person = infection.person[infection_idx] as usize;
                        let profile = infection.profile[infection_idx];
                        let profile_context = InfectionProfileContext {
                            hospital_acquired: infection.clinical_flags[infection_idx]
                                & INFECTION_HOSPITAL_ACQUIRED
                                != 0,
                            hospitalized: care_population.is_hospitalized(person),
                        };
                        if !(next > INFECTION_EPS) {
                            self.infection_mechanism_tracker
                                .deactivate(bacteria_idx, infection.any_mask[infection_idx]);
                            self.infection_genotypes.demote_active_to_retained(
                                bacteria_idx,
                                profile,
                                profile_context,
                            );
                            debug_assert_eq!(
                                infection.profile[infection_idx], profile,
                                "demotion must preserve the exact slab profile id"
                            );
                        } else {
                            self.infection_mechanism_tracker
                                .activate(bacteria_idx, infection.any_mask[infection_idx]);
                            self.infection_genotypes.promote_retained_to_active(
                                bacteria_idx,
                                profile,
                                profile_context,
                            );
                            debug_assert_eq!(
                                infection.profile[infection_idx], profile,
                                "promotion must preserve the exact slab profile id"
                            );
                        }
                    }
                    if !(next > INFECTION_EPS) && !clears {
                        #[cfg(test)]
                        if infection.clinical_flags[infection_idx] & INFECTION_CLINICAL_SEPSIS != 0
                        {
                            self.sepsis_fading_crossings.push((
                                timestep,
                                global_person,
                                bacteria_idx,
                                previous_level,
                                next,
                            ));
                        }
                        self.down_crossed_scratch.push(infection_idx);
                    }
                }
                updates += 1;
                checksum = checksum.rotate_left(9)
                    ^ next.to_bits()
                    ^ hazard.to_bits().rotate_left(17)
                    ^ (infection_idx as u64).rotate_left((bacteria_idx % 63) as u32);
                let episode = &mut infection.course[infection_idx];
                // Resolve ordinary symptoms without clearing tests or losing the onset history.
                // Below epsilon, strip_infection_clinical_state owns the counter updates.
                let flags = infection.clinical_flags[infection_idx];
                let resolved = general
                    && !clears
                    && next > INFECTION_EPS
                    && next <= resolution_level
                    && flags & (INFECTION_CLINICAL_SYMPTOMATIC | INFECTION_CLINICAL_SEPSIS)
                        == INFECTION_CLINICAL_SYMPTOMATIC;
                if resolved {
                    let person = infection.person[infection_idx] as usize;
                    infection.clinical_flags[infection_idx] &= !INFECTION_CLINICAL_SYMPTOMATIC;
                    decrement_person_count(&mut symptomatic_counts[person], symptomatic_people);
                    symptomatic_records_by_bacteria[bacteria_idx] -= 1;
                    episode.review_due = false;
                    mark_person_once(person, treatment_dirty, treatment_dirty_people);
                    if hospitalization {
                        mark_person_once(person, care_dirty, care_dirty_people);
                    }
                }
                // In `ba6e48c`, the post-route `if is_infected` block gates symptom
                // onset. Lingering records keep the flag clear and draw no onset. A
                // rebound makes the record eligible again.
                if clinical_progression
                    && !resolved
                    && !episode.immune_controlled
                    && !clears
                    && next > INFECTION_EPS
                    && infection.clinical_flags[infection_idx] & INFECTION_CLINICAL_SYMPTOMATIC == 0
                {
                    let probability = clinical_program.symptom_onset_probability(
                        bacteria_idx,
                        next,
                        infection.clearance_duration_days[infection_idx],
                    );
                    symptom_onset_evaluations += 1;
                    checksum ^= probability.to_bits().rotate_left(29);
                    if probability > 0.0 {
                        let person = infection.person[infection_idx] as usize;
                        let global_person = self.global_start + person;
                        let symptom_draw = splitmix64(
                            seed ^ timestep.wrapping_mul(0xDB4F_0B91_75AE_2165)
                                ^ (global_person as u64).wrapping_mul(0xBBE0_5633_03A4_61A5)
                                ^ (bacteria_idx as u64).wrapping_mul(0xA0F2_EE88_DA4D_0E55)
                                ^ 0x5BE0_CD19_137E_2179,
                        );
                        // STI symptom propensity was drawn once at acquisition.
                        // The bacterial threshold and delay still gate presentation.
                        if sti_kind.map_or_else(
                            || unit_f64(symptom_draw) < probability,
                            |_| {
                                infection.clearance_duration_days[infection_idx]
                                    < sti::PRESENTATION_WINDOW
                                    && episode.most_recent_symptom_onset_day == u32::MAX
                            },
                        ) {
                            if let Some(k) = sti_kind {
                                episode.bloodstream_involvement =
                                    sti::disseminates(k, infection.stream[infection_idx]);
                            }
                            if let Some(k) = incident {
                                self.sti_summary.0[k][1] += 1;
                            }
                            // Use each incident symptomatic presentation once.
                            // Identification, AST and symptom recurrences do not
                            // affect the following year's cause frequencies.
                            if general && episode.most_recent_symptom_onset_day == u32::MAX {
                                self.empiric.counts.record(
                                    self.travel_population.current_region(person) as usize,
                                    care_population.is_hospitalized(person),
                                    infection.syndrome[infection_idx],
                                    bacteria_idx,
                                );
                            }
                            episode.symptom_onset(clinical_output_day);
                            infection.clinical_flags[infection_idx] |=
                                INFECTION_CLINICAL_SYMPTOMATIC;
                            increment_person_count(
                                &mut symptomatic_counts[person],
                                symptomatic_people,
                            );
                            symptomatic_records_by_bacteria[bacteria_idx] += 1;
                            // The dirty treatment context rebuild derives
                            // syndrome membership from this authoritative
                            // slab flag; no resident syndrome cache exists.
                            mark_person_once(person, treatment_dirty, treatment_dirty_people);
                            if hospitalization {
                                mark_person_once(person, care_dirty, care_dirty_people);
                            }
                            symptom_onsets += 1;
                        }
                    }
                }
                if clinical_progression && !clears {
                    let person = infection.person[infection_idx] as usize;
                    let was_severe = infection.clinical_flags[infection_idx]
                        & INFECTION_CLINICAL_SEVERE_SYMPTOMATIC
                        != 0;
                    let severe_threshold = if general {
                        f64::from(episode.severe_symptom_threshold)
                    } else {
                        default_severe_threshold
                    };
                    let is_severe = infection.clinical_flags[infection_idx]
                        & INFECTION_CLINICAL_SYMPTOMATIC
                        != 0
                        && next > severe_threshold
                        && (sti_kind.is_none() || episode.bloodstream_involvement);
                    if is_severe != was_severe {
                        mark_person_once(person, treatment_dirty, treatment_dirty_people);
                        if is_severe {
                            episode.review_due = true;
                            infection.clinical_flags[infection_idx] |=
                                INFECTION_CLINICAL_SEVERE_SYMPTOMATIC;
                            severe_counts[person] = severe_counts[person].saturating_add(1);
                        } else {
                            infection.clinical_flags[infection_idx] &=
                                !INFECTION_CLINICAL_SEVERE_SYMPTOMATIC;
                            decrement_u8(&mut severe_counts[person]);
                        }
                        if hospitalization {
                            mark_person_once(person, care_dirty, care_dirty_people);
                        }
                    }
                }
                if general {
                    // Both the general and STI-specific dissemination decisions
                    // have run. Clinical recognition is a separate event.
                    if episode.bloodstream_involvement && sti::in_window(timestep) {
                        self.bloodstream_summary.observe(
                            bacteria_idx,
                            infection.syndrome[infection_idx],
                            episode,
                        );
                    }
                    // Current exposure includes treatment for any indication, including
                    // the final drug-assisted day. Symptoms use end-of-day state.
                    let active = !clears && next > INFECTION_EPS;
                    let flags = infection.clinical_flags[infection_idx];
                    if bacteria_idx == cdi::CDI {
                        let p = infection.person[infection_idx];
                        let person = p as usize;
                        self.cdi.clinical(
                            p,
                            infection.stream[infection_idx],
                            active
                                && (flags & INFECTION_CLINICAL_SYMPTOMATIC != 0
                                    || (flags & INFECTION_CLINICAL_SEPSIS != 0
                                        && episode.most_recent_symptom_onset_day != u32::MAX)),
                            infection.diagnostic_slot[infection_idx] != NO_DIAGNOSTIC_SLOT,
                            age_at_delta(self.age_days_at_anchor_by_person[person], cdi_age_delta),
                            care_population.is_hospitalized(person),
                            self.microbiomes.contains(person, cdi::CDI),
                            treatments.current_mask(person) & !episode.treatment_drugs,
                        );
                    }
                    if bone_joint && sti::in_window(timestep) {
                        let person = infection.person[infection_idx] as usize;
                        self.joints.day(
                            (person, bacteria_idx, infection.stream[infection_idx]),
                            u32::from(infection.clearance_duration_days[infection_idx]) + 1,
                            active && flags & INFECTION_CLINICAL_SYMPTOMATIC != 0,
                            episode.immune_controlled && !clears,
                            was_controlled && !episode.immune_controlled && !clears,
                            clears,
                            care_population.is_hospitalized(person),
                            episode.observed.ever_septic || flags & INFECTION_CLINICAL_SEPSIS != 0,
                        );
                    }
                    if let Some(k) = sti_kind.filter(|_| sti::in_window(timestep)) {
                        let counts = &mut self.sti_summary.0[k];
                        let person = infection.person[infection_idx] as usize;
                        counts[21] += 1;
                        let mut incidental =
                            treatments.current_mask(person) & !episode.treatment_drugs;
                        while incidental != 0 {
                            counts[sti::INCIDENTAL + incidental.trailing_zeros() as usize] += 1;
                            incidental &= incidental - 1;
                        }
                        if incident.is_some() {
                            if care_population.is_hospitalized(person)
                                && !episode.observed.inpatient
                            {
                                episode.observed.inpatient = true;
                                counts[5] += 1;
                            }
                            if episode.observed.ever_septic && !episode.observed.sepsis_counted {
                                episode.observed.sepsis_counted = true;
                                counts[6] += 1;
                            }
                            counts[20] += u64::from(clears);
                        }
                    }
                    episode.observe_day(
                        clinical_output_day,
                        if clears { 0.0 } else { next },
                        if active {
                            flags
                        } else {
                            flags & INFECTION_CLINICAL_SEPSIS
                        },
                        treatments.on_any_current_drug(infection.person[infection_idx] as usize),
                    );
                    if clears {
                        if episode.most_recent_symptom_onset_day != u32::MAX {
                            let h = &episode.observed;
                            let nonsevere = !h.ever_severe
                                && !h.ever_septic
                                && flags & INFECTION_CLINICAL_SEPSIS == 0;
                            for offset in 0..=usize::from(nonsevere) {
                                let start = external::RECOVERIES + 3 * offset;
                                daily_summary.add_external(start, 1);
                                daily_summary.add_external(start + 1, u64::from(!h.prescribed));
                                daily_summary.add_external(
                                    start + 2,
                                    u64::from(h.first_antibiotic_day.is_none()),
                                );
                            }
                        }
                        if episode.observed.entry != pathways::Entry::Outside {
                            self.pathway_summary.finish(
                                bacteria_idx,
                                infection.syndrome[infection_idx],
                                episode,
                                pathways::End::Clearance,
                            );
                        }
                        self.course_by_syndrome[infection.syndrome[infection_idx] as usize]
                            .recovered(episode, flags);
                    }
                }
                if let Some(outputs) = clinical_episode_outputs.as_mut() {
                    // B20 is an episode-entry observer, not a second testing
                    // rule. It runs after today's testing and final infection
                    // progression, freezes the entry setting, and backpatches
                    // later stages onto that retained entry row.
                    let person = infection.person[infection_idx] as usize;
                    let active_now = !clears && next > INFECTION_EPS;
                    let symptomatic = infection.clinical_flags[infection_idx]
                        & INFECTION_CLINICAL_SYMPTOMATIC
                        != 0;
                    let eligible = testing
                        && included_in_clinical_summary
                        && active_now
                        && symptomatic
                        && testing_program.identification_eligible(
                            bacteria_idx,
                            timestep,
                            infection.clearance_duration_days[infection_idx],
                            testing_rates,
                        );
                    let identified = active_now
                        && infection.diagnostic_slot[infection_idx] != NO_DIAGNOSTIC_SLOT;
                    let resistance_ready = !clears
                        && infection.clinical_flags[infection_idx]
                            & INFECTION_RESISTANCE_RESULT_READY
                            != 0;
                    let observe_treatment =
                        eligible || outputs.diagnostic_is_open(person, bacteria_idx);
                    let targeted_started_today = self
                        .schema6_targeted_starts
                        .get(&person)
                        .is_some_and(|mask| mask & (1u64 << bacteria_idx) != 0);
                    // Use activity already applied before clearance. A same-day
                    // clearance closes the episode but keeps this observation.
                    // Identification and a genuine targeted start remain required
                    // by the tracker. Only the intersection matters here.
                    let effective = if observe_treatment {
                        infection.output_effective_drug_mask(infection_idx)
                    } else {
                        0
                    };
                    let effective_targeted = effective != 0
                        && treatments.records_for_person(person).any(|exposure| {
                            exposure.is_current()
                                && exposure.context == TreatmentUseContext::Targeted
                                && effective & (1u64 << exposure.drug as usize) != 0
                        });
                    #[cfg(any(test, debug_assertions))]
                    if observe_treatment {
                        let mut current_targeted = 0u64;
                        for exposure in treatments.records_for_person(person) {
                            if exposure.is_current()
                                && exposure.context == TreatmentUseContext::Targeted
                            {
                                current_targeted |= 1u64 << exposure.drug as usize;
                            }
                        }
                        assert_eq!(
                            effective_targeted,
                            infection.output_effective_drug_mask(infection_idx) & current_targeted
                                != 0
                        );
                    }
                    outputs.observe_diagnostic(
                        clinical_output_day,
                        clinical_origin_retained,
                        person,
                        bacteria_idx,
                        care_population.is_hospitalized(person),
                        eligible,
                        identified,
                        resistance_ready,
                        targeted_started_today,
                        effective_targeted,
                        active_now,
                    );
                }
                // Transfer an unreported specimen before the active slot is released.
                // Capture all links at retirement, including replacements after ordering.
                if general && (clears || next <= INFECTION_EPS) {
                    let slot = infection.diagnostic_slot[infection_idx];
                    if slot != NO_DIAGNOSTIC_SLOT {
                        self.ast_followup.detach(
                            diagnostics,
                            slot,
                            late_ast::CourseAtReport::new(
                                infection.person[infection_idx] as usize,
                                bacteria_idx,
                                infection.stream[infection_idx],
                                clinical_output_day,
                                infection.course[infection_idx].treatment_drugs,
                            ),
                            diagnostic_site,
                        );
                    }
                }
                // Snapshot after the clinical update but before physical retirement,
                // while diagnostics and the actual clearance route are available.
                if let Some(observer) = &mut self.journeys {
                    let person = infection.person[infection_idx] as usize;
                    if observer.watching(person, bacteria_idx) {
                        let exit = if !clears {
                            None
                        } else if immune_clearance {
                            Some("cleared_immune")
                        } else if drug_assisted {
                            Some("cleared_drug")
                        } else {
                            Some("cleared_zero")
                        };
                        observer.observe(
                            bacteria_idx,
                            infection,
                            infection_idx,
                            diagnostics,
                            &self.infection_genotypes,
                            testing_program,
                            treatments,
                            care_population.is_hospitalized(person),
                            self.immunodeficient_by_person[person] != 0,
                            Some(journeys::Progression {
                                opening: previous_level,
                                hazard,
                                before_immune,
                                immune_event,
                                reduction: adjusted_antibiotic_effect(
                                    previous_level,
                                    infection.antibiotic_effect[infection_idx],
                                    infection.response_multiplier[infection_idx],
                                ),
                            }),
                            exit,
                        );
                    }
                }
                infection.clearance_duration_days[infection_idx] =
                    infection.clearance_duration_days[infection_idx].saturating_add(1);
                if clears {
                    self.clearance_scratch.push(ClearanceCandidate {
                        record: infection_idx,
                        drug_assisted,
                    });
                    clearance_candidates += 1;
                    immune_clearance_events += u64::from(immune_clearance);
                    drug_assisted_clearances += u64::from(drug_assisted);
                }
            }
            while let Some(infection_idx) = self.down_crossed_scratch.pop() {
                // Strip clinical memberships after the record loop releases its field
                // borrows so this call can borrow all of `self`. Drain the queue before
                // processing clearances. Records that clear physically never enter this
                // queue.
                self.strip_infection_clinical_state(bacteria_idx, infection_idx);
            }
            while let Some(candidate) = self.clearance_scratch.pop() {
                let infection_idx = candidate.record;
                // Physical clearance retires the episode only at zero or an
                // immune-clearance event. The canonical removal undoes every
                // membership, counter, stock, and scheduled-state
                // contribution and captures the pre-removal state. During a
                // steady-state replacement the
                // mechanism tracker is preserved only when both old and new
                // records are active; an EPS-class change is applied once
                // after the replacement is classified.
                let steady_state_replacement = self.steady_state_clearance_replacement;
                let replacement_level = self.program.bacteria_initial_level()[bacteria_idx];
                let replacement_active = replacement_level > INFECTION_EPS;
                let keep_tracker = steady_state_replacement && replacement_active;
                let ended_septic = self.infections[bacteria_idx].clinical_flags[infection_idx]
                    & INFECTION_CLINICAL_SEPSIS
                    != 0;
                let retired =
                    self.remove_infection_record(bacteria_idx, infection_idx, !keep_tracker);
                let cleared_person_idx = retired.person;
                if ended_septic && self.sepsis_infections_by_person[cleared_person_idx] == 0 {
                    self.recent_sepsis_recoveries
                        .insert(cleared_person_idx, timestep);
                }
                let daily_summary_exchange = &self.daily_summary_exchange;
                let hgt_donor_index = &mut self.hgt_donor_index;
                if steady_state_replacement {
                    // Remove the old record's final contribution and classify the
                    // replacement from its own state.
                    adjust_infection_context_stocks(
                        daily_summary_exchange,
                        self.worker_id,
                        bacteria_idx,
                        retired.context_class,
                        false,
                    );
                    // Remove S60/S69/B13 memberships here and restore them below for an
                    // above-epsilon replacement. The changes cancel for a like-for-like
                    // replacement. Use field-level borrows because `hgt_donor_index`
                    // remains mutably borrowed throughout this loop.
                    if retired.context_class.above_eps {
                        let mask = self.treatments.current_mask(cleared_person_idx);
                        current_state::infection_deactivated(
                            daily_summary_exchange,
                            &mut self.current_state,
                            self.worker_id,
                            cleared_person_idx,
                            bacteria_idx,
                            retired.syndrome,
                            included_in_clinical_summary,
                            retired.stored_positive,
                            mask,
                            self.program.drug_count(),
                        );
                        self.syndrome_primary_transition_scratch.push(
                            pack_syndrome_primary_transition(
                                cleared_person_idx,
                                bacteria_idx,
                                retired.syndrome,
                                false,
                            ),
                        );
                        #[cfg(test)]
                        {
                            self.syndrome_primary_transition_len_high_water_for_test = self
                                .syndrome_primary_transition_len_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.len());
                            self.syndrome_primary_transition_capacity_high_water_for_test = self
                                .syndrome_primary_transition_capacity_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.capacity());
                        }
                    }
                    let profile = self.infection_genotypes.register_new_infection_mask(
                        &self.program,
                        bacteria_idx,
                        retired.any_mask,
                        replacement_active,
                        InfectionProfileContext {
                            hospital_acquired: retired.hospital_acquired,
                            hospitalized: retired.hospitalized,
                        },
                    );
                    let has_any_resistance = self
                        .infection_genotypes
                        .profile_has_any_positive(bacteria_idx, profile);
                    let stored_resistance_positive = self
                        .infection_genotypes
                        .profile_has_any_stored_positive(bacteria_idx, profile);
                    let replacement_record = {
                        let infection = &mut self.infections[bacteria_idx];
                        infection.push(
                            retired.person as u32,
                            splitmix64(retired.stream ^ seed ^ 0xE703_7ED1_A0B4_28DB),
                            retired.any_mask,
                            retired.majority_mask,
                            profile,
                            retired.syndrome as u8,
                            replacement_level,
                            retired.baseline_change,
                            retired.response_multiplier,
                            next_resistance_activity_day(timestep),
                            retired.clearance_base_log_odds,
                            0,
                            retired.hospital_acquired,
                            has_any_resistance,
                            retired.was_carrier,
                        )
                    };
                    let replacement_context_class = InfectionContextClassification {
                        above_eps: replacement_active,
                        carrier: retired.was_carrier,
                        hospitalized: retired.hospitalized,
                        resistant: has_any_resistance,
                    };
                    if replacement_active && !retired.context_class.above_eps {
                        self.infection_mechanism_tracker
                            .activate(bacteria_idx, retired.any_mask);
                    }
                    // Update both the clinical count and the all-bacteria count when
                    // replacement changes above-epsilon membership. Replacing a lingering
                    // record with an active one adds a counted record.
                    if retired.context_class.above_eps != replacement_context_class.above_eps {
                        if replacement_context_class.above_eps {
                            self.active_above_eps_infections_by_person[cleared_person_idx] = self
                                .active_above_eps_infections_by_person[cleared_person_idx]
                                .saturating_add(1);
                        } else {
                            decrement_u8(
                                &mut self.active_above_eps_infections_by_person[cleared_person_idx],
                            );
                        }
                    }
                    if included_in_clinical_summary
                        && retired.context_class.above_eps != replacement_context_class.above_eps
                    {
                        if replacement_context_class.above_eps {
                            increment_person_count(
                                &mut self.active_clinical_infections_by_person[cleared_person_idx],
                                &mut self.clinically_infected_people,
                            );
                        } else {
                            decrement_person_count(
                                &mut self.active_clinical_infections_by_person[cleared_person_idx],
                                &mut self.clinically_infected_people,
                            );
                        }
                    }
                    adjust_infection_context_stocks(
                        daily_summary_exchange,
                        self.worker_id,
                        bacteria_idx,
                        replacement_context_class,
                        true,
                    );
                    // Add S60/S69/B13 memberships for the active replacement using the
                    // same field-level borrows.
                    if replacement_active {
                        let mask = self.treatments.current_mask(cleared_person_idx);
                        current_state::infection_activated(
                            daily_summary_exchange,
                            &mut self.current_state,
                            self.worker_id,
                            cleared_person_idx,
                            bacteria_idx,
                            retired.syndrome,
                            included_in_clinical_summary,
                            stored_resistance_positive,
                            mask,
                            self.program.drug_count(),
                        );
                        self.syndrome_primary_transition_scratch.push(
                            pack_syndrome_primary_transition(
                                cleared_person_idx,
                                bacteria_idx,
                                retired.syndrome,
                                true,
                            ),
                        );
                        #[cfg(test)]
                        {
                            self.syndrome_primary_transition_len_high_water_for_test = self
                                .syndrome_primary_transition_len_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.len());
                            self.syndrome_primary_transition_capacity_high_water_for_test = self
                                .syndrome_primary_transition_capacity_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.capacity());
                        }
                    }
                    let replacement_link = self.person_infections.insert(
                        cleared_person_idx,
                        bacteria_idx,
                        replacement_record,
                    );
                    self.infections[bacteria_idx].person_link[replacement_record] =
                        replacement_link;
                    self.post_infection_evaluations.schedule(
                        cleared_person_idx,
                        bacteria_idx,
                        timestep,
                    );
                } else {
                    adjust_infection_context_stocks(
                        daily_summary_exchange,
                        self.worker_id,
                        bacteria_idx,
                        retired.context_class,
                        false,
                    );
                    // Plain clearance removes S60/S69/B13 memberships with the same
                    // field-level borrows.
                    if retired.context_class.above_eps {
                        let mask = self.treatments.current_mask(cleared_person_idx);
                        current_state::infection_deactivated(
                            daily_summary_exchange,
                            &mut self.current_state,
                            self.worker_id,
                            cleared_person_idx,
                            bacteria_idx,
                            retired.syndrome,
                            included_in_clinical_summary,
                            retired.stored_positive,
                            mask,
                            self.program.drug_count(),
                        );
                        self.syndrome_primary_transition_scratch.push(
                            pack_syndrome_primary_transition(
                                cleared_person_idx,
                                bacteria_idx,
                                retired.syndrome,
                                false,
                            ),
                        );
                        #[cfg(test)]
                        {
                            self.syndrome_primary_transition_len_high_water_for_test = self
                                .syndrome_primary_transition_len_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.len());
                            self.syndrome_primary_transition_capacity_high_water_for_test = self
                                .syndrome_primary_transition_capacity_high_water_for_test
                                .max(self.syndrome_primary_transition_scratch.capacity());
                        }
                    }
                    decrement_u8(&mut self.active_infections_by_person[cleared_person_idx]);
                    // Undo the clinical and all-bacteria contributions only if the
                    // retired record was counted above the threshold. Lingering records
                    // have already left both counts.
                    if retired.context_class.above_eps {
                        decrement_u8(
                            &mut self.active_above_eps_infections_by_person[cleared_person_idx],
                        );
                    }
                    if included_in_clinical_summary && retired.context_class.above_eps {
                        decrement_person_count(
                            &mut self.active_clinical_infections_by_person[cleared_person_idx],
                            &mut self.clinically_infected_people,
                        );
                    }
                    self.acquisition_population.set_infected(
                        bacteria_idx,
                        cleared_person_idx,
                        false,
                    );
                }
                if let Some(index) = hgt_donor_index.as_mut() {
                    let next_infection_mask = if steady_state_replacement {
                        retired.any_mask
                    } else {
                        0
                    };
                    index.transition_infection(
                        cleared_person_idx,
                        bacteria_idx,
                        retired.any_mask,
                        next_infection_mask,
                        retired.microbiome_mask,
                    );
                }
                if !steady_state_replacement && retired.was_carrier {
                    // EQ-01 P3 G1: upstream gives a carrier whose infection
                    // resolved through drug activity a separate draw with
                    // probability `microbiome_clearance_probability_on_drug_treatment`
                    // to clear that carriage too (`src/rules/mod.rs:6582-6593`).
                    // On success the carriage record is removed and never
                    // resumed; otherwise ordinary carriage resumes as before.
                    let carriage_cleared = candidate.drug_assisted && {
                        drug_assisted_carriage_clearance_draws += 1;
                        self.clear_carriage_after_drug_assisted_resolution(
                            cleared_person_idx,
                            bacteria_idx,
                            timestep,
                            seed,
                        )
                    };
                    if carriage_cleared {
                        drug_assisted_carriage_clearances += 1;
                        checksum = checksum.rotate_left(13)
                            ^ ((self.global_start + cleared_person_idx) as u64)
                            ^ (bacteria_idx as u64).rotate_left(41);
                    } else {
                        self.resume_carriage_after_infection_episode(
                            cleared_person_idx,
                            bacteria_idx,
                            timestep,
                            seed,
                        );
                    }
                }
            }
            self.flush_syndrome_primary_transitions();
        }

        InfectionProgressReport {
            updates,
            mechanism_evaluations,
            clearance_candidates,
            immune_clearance_events,
            symptom_onset_evaluations,
            symptom_onsets,
            bacterial_test_evaluations,
            bacterial_identifications,
            resistance_test_evaluations,
            resistance_tests_initiated,
            resistance_result_evaluations,
            resistance_results,
            drug_assisted_clearances,
            drug_assisted_carriage_clearance_draws,
            drug_assisted_carriage_clearances,
            checksum,
        }
    }

    /// EQ-01 P3 G1: the carriage step of a drug-assisted infection resolution
    /// (upstream `775ab76` `src/rules/mod.rs:6582-6593`). The person carried
    /// the bacterium when the infection record retired; one keyed draw with the
    /// configured probability decides whether that carriage clears now. A
    /// successful draw records the clearance on the daily summary and removes
    /// the carriage record through the same pair ordinary clearance uses in
    /// `progress_microbiomes`, so carriage presence, acquisition date,
    /// mechanisms, carriage resistance, HGT donor membership and the
    /// acquisition flag clear together (upstream `clear_microbiome_compartment`,
    /// `:649-656`, plus `microbiome_cleared_today`). Returns whether carriage
    /// was cleared.
    fn clear_carriage_after_drug_assisted_resolution(
        &mut self,
        person: usize,
        bacteria: usize,
        timestep: u64,
        seed: u64,
    ) -> bool {
        debug_assert!(self.microbiomes.contains(person, bacteria));
        debug_assert!(!self.infection_episode_blocks_carriage(person, bacteria));
        let draw = drug_assisted_carriage_clearance_draw(
            seed,
            timestep,
            self.global_start + person,
            bacteria,
        );
        if unit_f64(draw)
            >= self
                .resistance_program
                .drug_assisted_carriage_clearance_probability()
        {
            return false;
        }
        self.daily_summary
            .record_microbiome_clearance(person, bacteria);
        self.remove_microbiome_record(person, bacteria);
        true
    }
}

#[inline]
fn infection_resistance_event_seed(
    seed: u64,
    timestep: u64,
    global_person: usize,
    bacteria: usize,
) -> u64 {
    seed ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
        ^ (global_person as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
        ^ (bacteria as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
}

#[inline]
fn next_resistance_activity_day(timestep: u64) -> u32 {
    timestep
        .checked_add(1)
        .and_then(|day| u32::try_from(day).ok())
        .expect("v3 resistance/activity eligibility day exceeds u32")
}

/// Every ordinary infection or same-day replacement becomes D16-eligible
/// one day after its v1 infection-start date. Synthetic initial state uses
/// eligibility day zero and, like v1's initialized `date_last_infected`, has
/// start day zero. This inverse is output-only and adds no per-record state.
#[inline]
fn infection_start_day_from_activity_eligibility(eligible_day: u32) -> u32 {
    eligible_day.saturating_sub(1)
}

#[inline]
fn resistance_activity_eligible(timestep: u64, eligible_day: u32) -> bool {
    timestep >= u64::from(eligible_day)
}

/// Official v1 `ed0243b4` output-only effectiveness threshold
/// (`EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD`, simulation.rs:86): S20 counts an
/// observable exposed infection when its maximum stored-precision per-drug
/// activity reaches this inclusive bound. It does not affect model dynamics.
const EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD: f64 = 0.5;

#[inline(always)]
fn current_v1_output_activity_terms(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    drug_idx: usize,
    syndrome_idx: usize,
    drug_level: f64,
    any_r: f64,
) -> [f64; 4] {
    let potency = program.pair_potency()[program.pair_index(bacteria_idx, drug_idx)];
    let penetration =
        program.syndrome_drug_penetration()[syndrome_idx * program.drug_count() + drug_idx];
    // Official 13e99a3 exact arithmetic (rules/mod.rs:6332-6341 for the stored
    // numerator write, :2475-2494 for the observation): the stored activity_r
    // is `base_potency * (level * penetration) * (1 - normalized_any_r)`, while
    // the max-possible denominator is `base_potency * level * penetration` and
    // the pure term is `base_potency * (1 - normalized).clamp(0, 1)`. Keep the
    // exact groupings (left-to-right) and the zero-max guard; do not regroup.
    let stored_any_r = current_v1_bounded_resistance(any_r);
    let normalized_any_r = if program.max_resistance_level() > 0.0 {
        stored_any_r / program.max_resistance_level()
    } else {
        0.0
    };
    let susceptible_fraction = (1.0 - normalized_any_r).clamp(0.0, 1.0);
    let effective_drug_level = drug_level * penetration;
    [
        half::f16::from_f64(potency * effective_drug_level * susceptible_fraction).to_f64(),
        potency * drug_level * penetration,
        potency * susceptible_fraction,
        potency,
    ]
}

#[inline(always)]
fn activity_terms(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    drug_idx: usize,
    syndrome_idx: usize,
    drug_level: f64,
    any_r: f64,
) -> [f64; 4] {
    let potency = program.pair_potency()[program.pair_index(bacteria_idx, drug_idx)];
    let penetration =
        program.syndrome_drug_penetration()[syndrome_idx * program.drug_count() + drug_idx];
    let susceptible_fraction = 1.0 - any_r / program.max_resistance_level();
    let max_activity = potency * drug_level * penetration;
    [
        max_activity * susceptible_fraction,
        max_activity,
        potency * susceptible_fraction,
        potency,
    ]
}

/// Expose the production activity calculation to `tests/v3_activity_projection.rs` so the
/// integration test checks the same arithmetic the simulation uses.
#[doc(hidden)]
pub fn activity_terms_for_integration_test(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    drug_idx: usize,
    syndrome_idx: usize,
    drug_level: f64,
    any_r: f64,
) -> [f64; 4] {
    activity_terms(
        program,
        bacteria_idx,
        drug_idx,
        syndrome_idx,
        drug_level,
        any_r,
    )
}

/// Expose the v1 stored-output projection to the same integration test.
#[doc(hidden)]
pub fn current_v1_output_activity_terms_for_integration_test(
    program: &V3ScientificProgram,
    bacteria_idx: usize,
    drug_idx: usize,
    syndrome_idx: usize,
    drug_level: f64,
    any_r: f64,
) -> [f64; 4] {
    current_v1_output_activity_terms(
        program,
        bacteria_idx,
        drug_idx,
        syndrome_idx,
        drug_level,
        any_r,
    )
}

#[inline(always)]
#[cfg(test)]
fn infection_prevention_activity(
    potency: f64,
    drug_level: f64,
    resistance: f64,
    max_resistance_level: f64,
) -> f64 {
    let normalized_resistance = if max_resistance_level <= f64::EPSILON {
        1.0
    } else {
        (resistance / max_resistance_level).clamp(0.0, 1.0)
    };
    potency * drug_level * (1.0 - normalized_resistance)
}

#[inline(always)]
fn infection_prevention_activity_from_normalized_resistance(
    potency: f64,
    drug_level: f64,
    normalized_resistance: f64,
) -> f64 {
    debug_assert!((0.0..=1.0).contains(&normalized_resistance));
    potency * drug_level * (1.0 - normalized_resistance)
}

/// The drug term of one infection-level update: the total drug effect
/// (explicit activity plus any MDR-TB bonus) scaled by the treatment-response
/// multiplier and `min(previous level, 1)` (upstream `775ab76`
/// `src/rules/mod.rs:6507-6519`). Shared by the level step and the EQ-01 P3 G1
/// drug-assisted classification so the two can never drift apart.
#[inline(always)]
fn adjusted_antibiotic_effect(
    old_level: f64,
    total_reduction_due_to_antibiotic: f64,
    antibiotic_effect_multiplier: f64,
) -> f64 {
    let activity = total_reduction_due_to_antibiotic * antibiotic_effect_multiplier;
    if old_level > 0.0 && old_level < 1.0 && activity > 1.0 {
        // The excess over one acts on today's growth. Report the same
        // pre-clamp reduction used in the bounded update.
        old_level + (activity - 1.0)
    } else {
        activity * old_level.min(1.0)
    }
}

#[inline(always)]
fn infection_level_step(
    old_level: f64,
    adjusted_baseline_change: f64,
    total_reduction_due_to_antibiotic: f64,
    antibiotic_effect_multiplier: f64,
    max_level: f64,
) -> f64 {
    // The previous bone/joint bound applies at every site. Using the
    // level-one result directly avoids loss of monotonicity from roundoff
    // when subtracting a nearly equal amount from the starting burden.
    if old_level > 0.0 && old_level < 1.0 {
        let activity = total_reduction_due_to_antibiotic * antibiotic_effect_multiplier;
        if activity > 1.0 {
            return (1.0 + adjusted_baseline_change - activity)
                .max(0.0)
                .min(max_level);
        }
    }
    let drug_term = adjusted_antibiotic_effect(
        old_level,
        total_reduction_due_to_antibiotic,
        antibiotic_effect_multiplier,
    );
    (old_level + adjusted_baseline_change - drug_term)
        .max(0.0)
        .min(max_level)
}

/// Upstream `775ab76` `DRUG_ASSISTED_CLEARANCE_EFFECT_THRESHOLD`
/// (`src/rules/mod.rs:87`).
const DRUG_ASSISTED_CLEARANCE_EFFECT_THRESHOLD: f64 = 1e-6;

/// EQ-01 P3 G1: whether one infection-level update retires a positive episode
/// through drug activity. Upstream (`src/rules/mod.rs:6529-6560`) classifies a
/// retiring episode with a positive previous level as an immune clearance when
/// the immune draw fired, otherwise as drug-assisted when the adjusted drug
/// effect of this update exceeds 1e-6 (strictly), and otherwise again as an
/// immune clearance. Only the drug-assisted class takes the carriage draw.
#[inline(always)]
fn infection_clearance_is_drug_assisted(
    previous_level: f64,
    next_level: f64,
    immune_clearance: bool,
    total_reduction_due_to_antibiotic: f64,
    antibiotic_effect_multiplier: f64,
) -> bool {
    !immune_clearance
        && previous_level > 0.0
        && next_level <= 0.0
        && adjusted_antibiotic_effect(
            previous_level,
            total_reduction_due_to_antibiotic,
            antibiotic_effect_multiplier,
        ) > DRUG_ASSISTED_CLEARANCE_EFFECT_THRESHOLD
}

/// EQ-01 P3 G1 RNG domain: the first 64 bits of
/// `SHA-256("amr-v3 EQ-01 P3 G1 drug-assisted carriage clearance draw")`.
/// It is new to the code base, and the
/// `drug_assisted_carriage_clearance_salt_is_distinct_from_every_shared_base_key`
/// test proves the resulting key differs from every other draw built on the
/// same `(day, person, bacterium)` base.
const DRUG_ASSISTED_CARRIAGE_CLEARANCE_DRAW_DOMAIN: u64 = 0x588E_6B5D_163A_7FB2;

/// EQ-01 P3 G1: the keyed carriage-clearance draw. It uses the same
/// `(day, person, bacterium)` base as `infection_resistance_event_seed` and
/// the carriage-resumption schedule (one infection record per pair retires at
/// most once per day, so the key is unique per decision), XOR the dedicated
/// domain above. Every v3 draw is counter-keyed rather than taken from a
/// sequential stream, so adding this draw cannot shift any other stream.
#[inline]
fn drug_assisted_carriage_clearance_draw(
    seed: u64,
    timestep: u64,
    global_person: usize,
    bacteria: usize,
) -> u64 {
    splitmix64(
        infection_resistance_event_seed(seed, timestep, global_person, bacteria)
            ^ DRUG_ASSISTED_CARRIAGE_CLEARANCE_DRAW_DOMAIN,
    )
}

#[inline(always)]
fn clearance_hazard(
    base_log_odds: f64,
    level: f64,
    duration_days: u16,
    level_log_odds_per_unit: f64,
) -> f64 {
    let log_odds =
        base_log_odds + level.max(0.0) * level_log_odds_per_unit + duration_days as f64 * 0.25;
    1.0 / (1.0 + (-log_odds).exp())
}

#[inline(always)]
fn microbiome_clearance_probability(
    base_log_odds: f64,
    acquired_day: u32,
    timestep: u64,
    duration_coefficient: f64,
    duration_max_effect: f64,
    antibiotic_log_odds: f64,
) -> f64 {
    let mut log_odds = base_log_odds + antibiotic_log_odds;
    // Day zero is a valid acquisition day. Skip the duration contribution only for the
    // missing sentinel.
    if acquired_day != MISSING_MICROBIOME_ACQUISITION_DAY {
        let days_carried = (timestep as i64 - acquired_day as i64) as f64;
        log_odds += (days_carried * duration_coefficient).max(duration_max_effect);
    }
    (1.0 / (1.0 + (-log_odds).exp())).clamp(0.0, 1.0)
}

/// Preserve the legacy acquisition-day component of the initial microbiome clearance
/// calendar's RNG key. An unknown date, such as pre-seeded `SyntheticStress` carriage,
/// contributes `0` just like day zero. Keep the raw missing sentinel out of the key.
#[inline(always)]
fn microbiome_legacy_seed_acquisition_day(acquired_day: u32) -> u32 {
    if acquired_day == MISSING_MICROBIOME_ACQUISITION_DAY {
        0
    } else {
        acquired_day
    }
}

#[inline(always)]
#[cfg(test)]
fn conditional_clearance_probability(base_probability: f64, total_probability: f64) -> f64 {
    if base_probability >= 1.0 {
        0.0
    } else {
        ((total_probability - base_probability) / (1.0 - base_probability)).clamp(0.0, 1.0)
    }
}

#[inline(always)]
fn treatment_clearance_correction_probability(base_odds: f64, antibiotic_log_odds: f64) -> f64 {
    let treatment_odds_multiplier = antibiotic_log_odds.exp();
    (base_odds * (treatment_odds_multiplier - 1.0) / (1.0 + base_odds * treatment_odds_multiplier))
        .clamp(0.0, 1.0)
}

/// Sanitizes a sampled or inherited resistance profile at an acquisition route
/// boundary: drops unknown mechanisms and every mechanism the bacterium cannot
/// host, using the canonical compiled per-bacterium host-eligible mask.
#[inline]
fn sanitize_acquired_profile(
    program: &V3ScientificProgram,
    acquisition_program: &AcquisitionProgram,
    bacteria_idx: usize,
    mask: u64,
) -> u64 {
    acquisition_program.sanitize_profile(mask) & program.host_eligible_mechanism_mask(bacteria_idx)
}

/// Assign responsibility for replacing a schedule after a host-mask repair.
/// `repair_microbiome_stored_record` uses the actual raw old mask to update the canonical
/// profile, the union of infection and carriage in the HGT index, and the scheduling
/// context. A changed mask forces the due day to be recomputed. The helper reports
/// whether it changed the record. For valid masks a single u64 AND and comparison
/// suffice, with no draws, writes or rescheduling.
#[cfg(feature = "v3-versioned-pair-events")]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MicrobiomeRepairSchedule {
    /// The caller installs one replacement immediately during progression, a direct
    /// versioned reschedule, calendar initialization or fused initialization. Repair
    /// advances the version to invalidate the old event. Installation advances it again.
    /// Leave no dirty mark for a later reschedule.
    CallerInstallsImmediate,
    /// The dirty-pair drain installs the sole replacement: later in the SAME
    /// progress_microbiomes call for the fused-mode queue drain, or at a
    /// subsequent progression pass for dynamic-scan and apply_activity
    /// repairs.
    DirtyDrainDeferred,
    /// At construction, calendar initialization will install one schedule per present
    /// pair. Leave no dirty mark.
    OwnedByCalendarInitialization,
}

#[allow(clippy::too_many_arguments)]
fn repair_microbiome_stored_record(
    program: &V3ScientificProgram,
    microbiomes: &mut DenseMicrobiomeStore,
    microbiome_genotypes: &mut CanonicalMicrobiomeGenotypeTable,
    hgt_donor_index: &mut Option<HgtDonorIndex>,
    acquisition_population: &AcquisitionPopulation,
    person: usize,
    bacteria: usize,
    #[cfg(feature = "v3-versioned-pair-events")] schedule_mode: MicrobiomeRepairSchedule,
    #[cfg(feature = "v3-versioned-pair-events")]
    microbiome_resistance_wheel: &mut MicrobiomeEventWheel,
    #[cfg(feature = "v3-versioned-pair-events")] microbiome_resistance_dirty_pairs: &mut Vec<u32>,
) -> bool {
    let host_mask = program.host_eligible_mechanism_mask(bacteria);
    let (raw_mask, old_profile) = microbiomes.mask_profile(person, bacteria);
    let sanitized_mask = raw_mask & host_mask;
    if sanitized_mask == raw_mask {
        return false;
    }
    let profile = microbiome_genotypes.transition_canonical_mask(
        program,
        bacteria,
        old_profile,
        raw_mask,
        sanitized_mask,
    );
    microbiomes.set_mask_profile(person, bacteria, sanitized_mask, profile);
    let prepared = hgt_donor_index.as_ref().and_then(|index| {
        index.prepare_microbiome_transition(person, bacteria, raw_mask, sanitized_mask)
    });
    if let Some(prepared) = prepared {
        let infection_present = acquisition_population.is_infected(bacteria, person);
        hgt_donor_index
            .as_mut()
            .expect("v3 prepared HGT transition lost its donor index")
            .apply_prepared_microbiome_transition(prepared, infection_present);
    }
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        microbiomes.set_reversion_due(person, bacteria, MICROBIOME_REVERSION_UNSCHEDULED);
        microbiomes.set_resistance_context(
            person,
            bacteria,
            MICROBIOME_RESISTANCE_CONTEXT_UNSCHEDULED,
        );
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        // Invalidate the old version before any due event based on the raw state can
        // execute. Zero is reserved. When the version wraps from `u16::MAX` to 1, purge
        // stale entries with that version before dispatch can see the reused value. Valid
        // records return early, leaving their version, wheel, queue and schedule
        // unchanged.
        let version = microbiomes.replace_resistance_schedule(person, bacteria);
        if version.wrapped {
            microbiome_resistance_wheel.remove_pair(microbiome_pair(
                person,
                bacteria,
                program.bacteria_count(),
            ));
        }
        if matches!(schedule_mode, MicrobiomeRepairSchedule::DirtyDrainDeferred) {
            microbiome_resistance_dirty_pairs.push(microbiome_pair(
                person,
                bacteria,
                program.bacteria_count(),
            ));
        }
    }
    true
}

/// The infection-side half of the stored-state invariant: repairs raw
/// host-ineligible bits in a stored infection record from the ACTUAL raw old
/// mask (tracker, raise-only genotype-profile transition, HGT donor index),
/// keeping majority a subset of any. Returns whether a repair occurred.
/// Identity for already-valid records.
#[allow(clippy::too_many_arguments)]
fn repair_infection_stored_record(
    program: &V3ScientificProgram,
    infection: &mut InfectionSlab,
    infection_idx: usize,
    bacteria_idx: usize,
    infection_genotypes: &mut ResistanceGenotypeTable,
    infection_mechanism_tracker: &mut InfectionMechanismTracker,
    hgt_donor_index: &mut Option<HgtDonorIndex>,
    microbiomes: &DenseMicrobiomeStore,
    care_population: &CarePopulation,
) -> bool {
    let host_mask = program.host_eligible_mechanism_mask(bacteria_idx);
    let raw_any_mask = infection.any_mask[infection_idx];
    let raw_majority_mask = infection.majority_mask[infection_idx];
    let sanitized_any_mask = raw_any_mask & host_mask;
    let sanitized_majority_mask = raw_majority_mask & sanitized_any_mask;
    if sanitized_any_mask == raw_any_mask && sanitized_majority_mask == raw_majority_mask {
        return false;
    }
    let person = infection.person[infection_idx] as usize;
    let profile_context = InfectionProfileContext {
        hospital_acquired: infection.clinical_flags[infection_idx] & INFECTION_HOSPITAL_ACQUIRED
            != 0,
        hospitalized: care_population.is_hospitalized(person),
    };
    let microbiome_mask = if microbiomes.contains(person, bacteria_idx) {
        microbiomes.mask(person, bacteria_idx) & host_mask
    } else {
        0
    };
    // Repair the physical mask in both states. Above the threshold, update active
    // mechanism tracking and the genotype reference. For a lingering record, change only
    // the retained profile reference.
    let record_active = infection.level[infection_idx] > INFECTION_EPS;
    if record_active {
        infection_mechanism_tracker.transition(bacteria_idx, raw_any_mask, sanitized_any_mask);
    }
    infection.profile[infection_idx] = if record_active {
        infection_genotypes.transition_mask_with_context(
            program,
            bacteria_idx,
            infection.profile[infection_idx],
            sanitized_any_mask,
            true,
            profile_context,
        )
    } else {
        // Use the same retained-reference transition as ordinary updates so repair cannot
        // recalculate the profile differently.
        infection_genotypes.transition_retained_mask(
            program,
            bacteria_idx,
            infection.profile[infection_idx],
            sanitized_any_mask,
            true,
        )
    };
    infection.any_mask[infection_idx] = sanitized_any_mask;
    infection.majority_mask[infection_idx] = sanitized_majority_mask;
    if let Some(index) = hgt_donor_index.as_mut() {
        index.transition_infection(
            person,
            bacteria_idx,
            raw_any_mask,
            sanitized_any_mask,
            microbiome_mask,
        );
    }
    true
}

#[inline]
fn microbiome_antibiotic_activity_from_mask(
    program: &V3ScientificProgram,
    pair_potency_row: *const f64,
    exposures: &[TreatmentActivityExposure],
    bacteria: usize,
    mask: u64,
) -> f64 {
    debug_assert!(!pair_potency_row.is_null());
    let mut antibiotic_log_odds = 0.0f64;
    if mask == 0 && zero_mask_susceptible_fast_path_available(program.max_resistance_level()) {
        for exposure in exposures {
            if exposure.level <= 0.1 {
                continue;
            }
            let drug = exposure.drug as usize;
            debug_assert!(drug < program.drug_count());
            let activity = (unsafe { *pair_potency_row.add(drug) } * exposure.level).max(0.0);
            if activity > 0.1 {
                antibiotic_log_odds +=
                    activity * program.antibiotic_clearance_log_odds_per_unit_activity();
            }
        }
        return antibiotic_log_odds;
    }
    let max_resistance = program.max_resistance_level();
    for exposure in exposures {
        if exposure.level <= 0.1 {
            continue;
        }
        let drug = exposure.drug as usize;
        debug_assert!(drug < program.drug_count());
        let resistance = microbiome_resistance_level_from_mask(program, bacteria, drug, mask);
        let normalized_resistance = if max_resistance <= f64::EPSILON {
            1.0
        } else {
            (resistance / max_resistance).clamp(0.0, 1.0)
        };
        let activity = (unsafe { *pair_potency_row.add(drug) }
            * exposure.level
            * (1.0 - normalized_resistance))
            .max(0.0);
        if activity > 0.1 {
            antibiotic_log_odds +=
                activity * program.antibiotic_clearance_log_odds_per_unit_activity();
        }
    }
    antibiotic_log_odds
}

#[inline(always)]
fn zero_mask_susceptible_fast_path_available(max_resistance_level: f64) -> bool {
    max_resistance_level.is_finite() && max_resistance_level > f64::EPSILON
}

#[inline(always)]
fn microbiome_resistance_level_from_mask(
    program: &V3ScientificProgram,
    bacteria: usize,
    drug: usize,
    mask: u64,
) -> f64 {
    program.canonical_microbiome_resistance(bacteria, drug, mask) * program.max_resistance_level()
}

#[inline(always)]
fn microbiome_antibiotic_activity_from_exposures(
    program: &V3ScientificProgram,
    pair_potency_by_drug: *const f64,
    bacteria: usize,
    exposures: &[MicrobiomeProgressionExposure],
    mask: u64,
) -> f64 {
    debug_assert!(!pair_potency_by_drug.is_null());
    let mut antibiotic_log_odds = 0.0f64;
    for exposure in exposures {
        let drug = exposure.drug as usize;
        let normalized_resistance = program.canonical_microbiome_resistance(bacteria, drug, mask);
        let potency_index = exposure.potency_base as usize + bacteria;
        debug_assert!(potency_index < program.pair_count());
        let activity = (unsafe { *pair_potency_by_drug.add(potency_index) }
            * exposure.level
            * (1.0 - normalized_resistance))
            .max(0.0);
        if activity > 0.1 {
            antibiotic_log_odds +=
                activity * program.antibiotic_clearance_log_odds_per_unit_activity();
        }
    }
    antibiotic_log_odds
}

#[inline]
fn microbiome_resistance_event_seed(
    seed: u64,
    timestep: u64,
    global_person: usize,
    bacteria: usize,
) -> u64 {
    seed ^ timestep.wrapping_mul(0xE703_7ED1_A0B4_28DB)
        ^ (global_person as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
        ^ (bacteria as u64).wrapping_mul(0x5899_65CC_7537_4CC3)
}

fn apply_birth_cohort_vaccination(
    population: &mut AcquisitionPopulation,
    program: &V3ScientificProgram,
    due_people: &[u32],
    active_day: u64,
    seed: u64,
) -> BirthVaccinationReport {
    if due_people.is_empty() {
        return BirthVaccinationReport::default();
    }
    let rng = CounterRngKey::new(seed);
    let mut report = BirthVaccinationReport::default();
    for &bacteria_u8 in program.birth_vaccination_bacteria() {
        let bacteria = bacteria_u8 as usize;
        let threshold = program.birth_vaccination_threshold_q32(bacteria, active_day);
        if threshold == 0 {
            continue;
        }
        for &person_u32 in due_people {
            let person = person_u32 as usize;
            debug_assert!(person < population.people());
            if population.is_vaccinated(bacteria, person) {
                continue;
            }
            let global_person = population.global_person(person) as u64;
            let draw = rng.draw_u64(
                global_person,
                active_day,
                BIRTH_VACCINATION_STREAM,
                bacteria as u64,
            );
            if (draw as u32) > threshold {
                continue;
            }

            population.set_vaccinated(bacteria, person, true);
            report.events = report.events.wrapping_add(1);
            let witness = birth_vaccination_assignment_witness(global_person, active_day, bacteria);
            report.witness_sum = report.witness_sum.wrapping_add(witness);
            report.witness_xor ^= witness;
        }
    }
    report
}

#[inline]
fn birth_vaccination_assignment_witness(
    global_person: u64,
    active_day: u64,
    bacteria: usize,
) -> u64 {
    splitmix64(
        global_person.wrapping_mul(0xA076_1D64_78BD_642F)
            ^ active_day.wrapping_mul(0xE703_7ED1_A0B4_28DB)
            ^ (bacteria as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
            ^ BIRTH_VACCINATION_WITNESS_DOMAIN,
    )
}

#[inline(always)]
fn unit_f64(draw: u64) -> f64 {
    ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

const ACQ14_EVENT_PREVENTION_DRAW_DOMAIN: u64 = 0xBB67_AE85_84CA_A73B;
const ACQ14_DRUG_PREVENTION_DRAW_MULTIPLIER: u64 = 0xD1B5_4A32_D192_ED03;

#[inline(always)]
fn infection_prevention_drug_draw(event_stream: u64, timestep: u64, drug: usize) -> u64 {
    splitmix64(
        event_stream
            ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ (drug as u64).wrapping_mul(ACQ14_DRUG_PREVENTION_DRAW_MULTIPLIER)
            ^ ACQ14_EVENT_PREVENTION_DRAW_DOMAIN,
    )
}

#[cfg(test)]
#[inline(always)]
fn infection_prevention_event_draw(
    event_stream: u64,
    timestep: u64,
    any_qualifying: bool,
) -> Option<u64> {
    any_qualifying.then(|| {
        splitmix64(
            event_stream
                ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ ACQ14_EVENT_PREVENTION_DRAW_DOMAIN,
        )
    })
}

#[inline(always)]
fn infection_prevention_activity_qualifies(
    potency: f64,
    level: f64,
    normalized_resistance: f64,
) -> bool {
    infection_prevention_activity_from_normalized_resistance(potency, level, normalized_resistance)
        > 0.5
}

fn microbiome_resistance_context(active_generation: u32, hospitalized: bool) -> u32 {
    (active_generation & MICROBIOME_RESISTANCE_GENERATION_MASK)
        | (u32::from(hospitalized) * MICROBIOME_RESISTANCE_HOSPITAL_BIT)
}

#[derive(Default)]
struct HgtFrontierCursor {
    group: usize,
    group_end: usize,
    group_seed: u64,
    path: usize,
    donor_count: usize,
}

struct HgtFrontierPath {
    path_idx: usize,
    path_seed: u64,
    streams: [u64; 3],
    first: [usize; 3],
}

/// Slots of the donor ordinal filter: the person-space sets that the hospital
/// and antibiotic correction streams keep donors from.
const HGT_FILTER_HOSPITALIZED: usize = 0;
const HGT_FILTER_PRESSURE: usize = 1;

/// HGT antibiotic pressure: some treatment exposure strictly above this level.
const HGT_ANTIBIOTIC_PRESSURE_LEVEL: f64 = 0.5;

#[inline]
fn hgt_group_seed(phase_seed: u64, donor: u8, mechanism: u8) -> u64 {
    phase_seed
        ^ (donor as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
        ^ (mechanism as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
}

#[inline]
fn hgt_path_seed(group_seed: u64, recipient: u8) -> u64 {
    group_seed ^ (recipient as u64).wrapping_mul(0xD6E8_FD93_3C8D_4F13)
}

#[inline]
fn hgt_streams(path_seed: u64) -> [u64; 3] {
    [
        splitmix64(path_seed ^ 0x243F_6A88_85A3_08D3),
        splitmix64(path_seed ^ 0x1319_8A2E_0370_7344),
        splitmix64(path_seed ^ 0xA409_3822_299F_31D0),
    ]
}

#[inline(always)]
fn hgt_geometric_failures(
    compiled: bool,
    program: &ResistanceDynamicsProgram,
    table_id: u16,
    draw: u64,
    probability: f64,
    inverse_log_failure: f64,
    maximum_failures: usize,
) -> usize {
    if compiled {
        return program.hgt_geometric_failures_bounded(
            table_id,
            probability,
            draw,
            maximum_failures,
        );
    }
    hgt_geometric_failures_log(draw, probability, inverse_log_failure).min(maximum_failures)
}

#[inline(always)]
fn hgt_geometric_failures_log(draw: u64, probability: f64, inverse_log_failure: f64) -> usize {
    if probability >= 1.0 {
        return 0;
    }
    let open_unit = (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64));
    (open_unit.ln() * inverse_log_failure)
        .floor()
        .max(0.0)
        .min(usize::MAX as f64) as usize
}

fn append_hgt_dense_candidates(
    candidates: &mut Vec<u32>,
    people: usize,
    program: &ResistanceDynamicsProgram,
    table_id: u16,
    probability: f64,
    inverse_log_failure: f64,
    compiled: bool,
    mut stream: u64,
) {
    if probability <= 0.0 {
        return;
    }
    let mut person = hgt_geometric_failures(
        compiled,
        program,
        table_id,
        stream,
        probability,
        inverse_log_failure,
        people,
    );
    while person < people {
        candidates.push(person as u32);
        stream = splitmix64(stream);
        person = person
            .saturating_add(1)
            .saturating_add(hgt_geometric_failures(
                compiled,
                program,
                table_id,
                stream,
                probability,
                inverse_log_failure,
                people,
            ));
    }
}

fn append_hgt_frontier_candidates(
    candidates: &mut Vec<u32>,
    frontier: &[u32],
    program: &ResistanceDynamicsProgram,
    table_id: u16,
    probability: f64,
    inverse_log_failure: f64,
    compiled: bool,
    mut stream: u64,
) {
    if probability <= 0.0 {
        return;
    }
    let mut position = hgt_geometric_failures(
        compiled,
        program,
        table_id,
        stream,
        probability,
        inverse_log_failure,
        frontier.len(),
    );
    while position < frontier.len() {
        candidates.push(frontier[position]);
        stream = splitmix64(stream);
        position = position
            .saturating_add(1)
            .saturating_add(hgt_geometric_failures(
                compiled,
                program,
                table_id,
                stream,
                probability,
                inverse_log_failure,
                frontier.len(),
            ));
    }
}

fn append_hgt_donor_candidates(
    candidates: &mut Vec<u32>,
    index: &HgtDonorIndex,
    bacteria: usize,
    mechanism: usize,
    program: &ResistanceDynamicsProgram,
    table_id: u16,
    probability: f64,
    inverse_log_failure: f64,
    compiled: bool,
    mut stream: u64,
    mut position: usize,
    donor_count: usize,
) {
    while position < donor_count {
        candidates.push(
            index
                .select(bacteria, mechanism, position)
                .expect("v3 HGT donor rank/select count diverged"),
        );
        stream = splitmix64(stream);
        position = position
            .saturating_add(1)
            .saturating_add(hgt_geometric_failures(
                compiled,
                program,
                table_id,
                stream,
                probability,
                inverse_log_failure,
                donor_count,
            ));
    }
}

fn acquisition_expected_hazard_bacteria(bacteria_count: usize) -> Option<usize> {
    let raw = std::env::var_os("AMR_V3_ACQUISITION_EXPECTED_HAZARD_BACTERIA")?;
    let value = raw.into_string().unwrap_or_else(|_| {
        panic!("AMR_V3_ACQUISITION_EXPECTED_HAZARD_BACTERIA must be valid UTF-8")
    });
    let bacteria = value.parse::<usize>().unwrap_or_else(|error| {
        panic!("invalid AMR_V3_ACQUISITION_EXPECTED_HAZARD_BACTERIA={value:?}: {error}")
    });
    assert!(
        bacteria < bacteria_count,
        "AMR_V3_ACQUISITION_EXPECTED_HAZARD_BACTERIA={bacteria} exceeds bacterium count {bacteria_count}"
    );
    Some(bacteria)
}

fn hgt_presence_guard_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_HGT_PRESENCE_GUARD").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

/// Detect an explicit request to disable the donor index. HGT requires the index, while
/// `AMR_V3_HGT_DONOR_FRONTIER` controls only how to sample candidates. Reject index-off
/// construction when HGT is enabled to avoid silently disabling transfers.
fn hgt_donor_index_retired_override() -> bool {
    matches!(
        std::env::var("AMR_V3_HGT_DONOR_INDEX").as_deref(),
        Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
    )
}

fn hgt_donor_frontier_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_HGT_DONOR_FRONTIER").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

#[cfg(any(test, debug_assertions))]
fn hgt_donor_index_validation_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        matches!(
            std::env::var("AMR_V3_HGT_DONOR_INDEX_VALIDATE").as_deref(),
            Ok("1") | Ok("true") | Ok("TRUE") | Ok("yes") | Ok("YES") | Ok("on") | Ok("ON")
        )
    })
}

fn hgt_compiled_geometric_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_HGT_COMPILED_GEOMETRIC").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn acquisition_direct_microbiome_commit_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_ACQUISITION_DIRECT_MICROBIOME_COMMIT").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn acquisition_insert_prefetch_distance() -> usize {
    static DISTANCE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *DISTANCE.get_or_init(|| {
        std::env::var("AMR_V3_ACQUISITION_INSERT_PREFETCH_DISTANCE")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .map(|distance| distance.min(4_096))
            .unwrap_or(12)
    })
}

fn acquisition_insert_prefetch_occupancy_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_ACQUISITION_INSERT_PREFETCH_OCCUPANCY").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

// Tests override the new-pair route per thread. A value of 0 reads the environment, 1
// selects fused and -1 selects non-fused. The drop guard restores the previous value even
// on panic. Production never reads this thread-local state.
#[cfg(test)]
thread_local! {
    static FUSED_NEW_PAIR_RESISTANCE_TEST_OVERRIDE: std::cell::Cell<i8> =
        const { std::cell::Cell::new(0) };
}

/// Restores the previous override state on drop, including on panic.
#[cfg(test)]
struct FusedRouteOverrideGuard {
    previous: i8,
}

#[cfg(test)]
impl FusedRouteOverrideGuard {
    fn set(value: i8) -> Self {
        let previous = FUSED_NEW_PAIR_RESISTANCE_TEST_OVERRIDE
            .with(|override_value| override_value.replace(value));
        Self { previous }
    }

    fn non_fused() -> Self {
        Self::set(-1)
    }

    fn fused() -> Self {
        Self::set(1)
    }
}

#[cfg(test)]
impl Drop for FusedRouteOverrideGuard {
    fn drop(&mut self) {
        FUSED_NEW_PAIR_RESISTANCE_TEST_OVERRIDE.with(|value| value.set(self.previous));
    }
}

fn fused_new_pair_resistance_enabled() -> bool {
    #[cfg(test)]
    match FUSED_NEW_PAIR_RESISTANCE_TEST_OVERRIDE.with(|value| value.get()) {
        1 => return true,
        -1 => return false,
        _ => {}
    }
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_FUSED_NEW_PAIR_RESISTANCE").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn deferred_carrier_reconciliation_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_DEFERRED_CARRIER_RECONCILIATION").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

#[cfg(target_arch = "x86_64")]
fn native_carrier_reconciliation_available() -> bool {
    cfg!(feature = "native-c-kernels")
        && std::is_x86_feature_detected!("avx2")
        && std::is_x86_feature_detected!("avx512f")
        && std::is_x86_feature_detected!("avx512dq")
        && std::is_x86_feature_detected!("bmi2")
}

#[cfg(not(target_arch = "x86_64"))]
fn native_carrier_reconciliation_available() -> bool {
    false
}

fn native_carrier_reconciliation_enabled() -> bool {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ENABLED.get_or_init(|| {
        !matches!(
            std::env::var("AMR_V3_NATIVE_CARRIER_RECONCILIATION").as_deref(),
            Ok("0") | Ok("false") | Ok("FALSE") | Ok("no") | Ok("NO") | Ok("off") | Ok("OFF")
        )
    })
}

fn native_carrier_reconciliation_min_records() -> usize {
    static MIN_RECORDS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *MIN_RECORDS.get_or_init(|| {
        std::env::var("AMR_V3_NATIVE_CARRIER_MIN_RECORDS")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(8)
    })
}

#[inline(always)]
fn testing_context(
    context: AcquisitionPersonContext,
    immunodeficient: bool,
    has_sepsis: bool,
) -> TestingContext {
    TestingContext {
        region: context.region as usize,
        hospitalized: context.in_hospital,
        immunodeficient,
        has_sepsis,
    }
}

fn spawn_worker(
    worker_id: usize,
    global_start: usize,
    global_end: usize,
    requested_cpu: Option<usize>,
    exchange_mode_override: Option<ExchangeModeOverride>,
    config: GenotypeEpochRuntimeConfig,
    program: Arc<V3ScientificProgram>,
    acquisition_program: Arc<AcquisitionProgram>,
    acquisition_envelopes: Arc<AcquisitionEnvelopeTable>,
    profile_exchange: Arc<ProfileReservoirExchange>,
    syndrome_program: Arc<SyndromeAcquisitionProgram>,
    clinical_program: Arc<ClinicalProgressionProgram>,
    testing_program: Arc<TestingProgram>,
    care_program: Arc<CareProgram>,
    treatment_program: Arc<TreatmentProgram>,
    resistance_program: Arc<ResistanceDynamicsProgram>,
    mortality_program: Arc<MortalityProgram>,
    lifecycle_program: Arc<LifecycleProgram>,
    demography_program: Arc<DemographyProgram>,
    summary_exchange: Arc<SummaryExchange>,
    daily_summary_exchange: Arc<DailySummaryExchange>,
    regional_resistance_exchange: Arc<RegionalResistanceExchange>,
    #[cfg(feature = "v3-b17-mode-observer")] b17_mode_observer: Arc<B17ModeObserverExchange>,
    epoch_exchange_barrier: Arc<EpochBarrier>,
    pipelined_epoch_exchange: Arc<PipelinedEpochExchange>,
    capture_initialization_census: bool,
    capture_comparison_identity: bool,
    ready: Sender<WorkerStartupReport>,
    fault: FaultSignal,
) -> std::io::Result<WorkerHandle> {
    // Tests inject a spawn error for one worker to exercise cleanup of the workers
    // already started.
    #[cfg(test)]
    if worker_id == SPAWN_FAIL_AT_WORKER_FOR_TEST.load(Ordering::Relaxed) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::Other,
            "test-injected worker spawn failure",
        ));
    }
    let (tx, rx) = mpsc::channel();
    let join = thread::Builder::new()
        .name(format!("amr-v3-genotype-{worker_id}"))
        .spawn(move || {
            // Set the shared fault flag whenever this thread exits, including during
            // unwinding, so waiting peers can leave their coordination loops.
            let _exit_guard = WorkerExitGuard(fault);
            worker_loop(
                worker_id,
                global_start,
                global_end,
                requested_cpu,
                exchange_mode_override,
                &config,
                program,
                acquisition_program,
                acquisition_envelopes,
                profile_exchange,
                syndrome_program,
                clinical_program,
                testing_program,
                care_program,
                treatment_program,
                resistance_program,
                mortality_program,
                lifecycle_program,
                demography_program,
                summary_exchange,
                daily_summary_exchange,
                regional_resistance_exchange,
                #[cfg(feature = "v3-b17-mode-observer")]
                b17_mode_observer,
                epoch_exchange_barrier,
                pipelined_epoch_exchange,
                capture_initialization_census,
                capture_comparison_identity,
                ready,
                rx,
            )
        })?;
    Ok(WorkerHandle {
        tx,
        join: Some(join),
    })
}

/// Tests can make `spawn_worker` fail for one worker ID and check that the constructor
/// signals the fault, stops and joins every worker already started, and reports the
/// joined count.
#[cfg(test)]
static SPAWN_FAIL_AT_WORKER_FOR_TEST: AtomicUsize = AtomicUsize::new(usize::MAX);

/// On construction failure, send `Stop` to each live channel, join every handle and
/// return the number joined.
fn stop_and_join_workers(workers: &mut Vec<WorkerHandle>) -> usize {
    for worker in workers.iter() {
        let _ = worker.tx.send(WorkerCommand::Stop);
    }
    let mut joined = 0usize;
    for worker in workers.iter_mut() {
        if let Some(join) = worker.join.take() {
            let _ = join.join();
            joined += 1;
        }
    }
    joined
}

/// Tests can make a worker panic after the construction merge but before reporting
/// readiness. The constructor must detect the missing report.
#[cfg(test)]
static STARTUP_PANIC_WORKER_FOR_TEST: AtomicUsize = AtomicUsize::new(usize::MAX);

/// Tests select a worker and a one-based `Run` ordinal to trigger a panic while
/// processing that command. Each worker counts its own run commands.
#[cfg(test)]
static POST_DISPATCH_PANIC_WORKER_FOR_TEST: AtomicUsize = AtomicUsize::new(usize::MAX);
#[cfg(test)]
static POST_DISPATCH_PANIC_RUN_ORDINAL: AtomicUsize = AtomicUsize::new(usize::MAX);

fn worker_loop(
    worker_id: usize,
    global_start: usize,
    global_end: usize,
    requested_cpu: Option<usize>,
    exchange_mode_override: Option<ExchangeModeOverride>,
    config: &GenotypeEpochRuntimeConfig,
    program: Arc<V3ScientificProgram>,
    acquisition_program: Arc<AcquisitionProgram>,
    acquisition_envelopes: Arc<AcquisitionEnvelopeTable>,
    profile_exchange: Arc<ProfileReservoirExchange>,
    syndrome_program: Arc<SyndromeAcquisitionProgram>,
    clinical_program: Arc<ClinicalProgressionProgram>,
    testing_program: Arc<TestingProgram>,
    care_program: Arc<CareProgram>,
    treatment_program: Arc<TreatmentProgram>,
    resistance_program: Arc<ResistanceDynamicsProgram>,
    mortality_program: Arc<MortalityProgram>,
    lifecycle_program: Arc<LifecycleProgram>,
    demography_program: Arc<DemographyProgram>,
    summary_exchange: Arc<SummaryExchange>,
    daily_summary_exchange: Arc<DailySummaryExchange>,
    regional_resistance_exchange: Arc<RegionalResistanceExchange>,
    #[cfg(feature = "v3-b17-mode-observer")] b17_mode_observer: Arc<B17ModeObserverExchange>,
    epoch_exchange_barrier: Arc<EpochBarrier>,
    pipelined_epoch_exchange: Arc<PipelinedEpochExchange>,
    capture_initialization_census: bool,
    capture_comparison_identity: bool,
    ready: Sender<WorkerStartupReport>,
    rx: Receiver<WorkerCommand>,
) {
    let affinity = requested_cpu.map_or_else(CpuAffinity::unpinned, pin_current_thread);
    let mut shard = GenotypeShard::new(
        worker_id,
        global_start,
        global_end,
        affinity,
        config,
        program,
        acquisition_program,
        acquisition_envelopes,
        profile_exchange,
        syndrome_program,
        clinical_program,
        testing_program,
        care_program,
        treatment_program,
        resistance_program,
        mortality_program,
        lifecycle_program,
        demography_program,
        summary_exchange,
        daily_summary_exchange,
        regional_resistance_exchange,
        #[cfg(feature = "v3-b17-mode-observer")]
        b17_mode_observer,
        epoch_exchange_barrier,
        pipelined_epoch_exchange,
        exchange_mode_override,
    );
    #[cfg(test)]
    if worker_id == STARTUP_PANIC_WORKER_FOR_TEST.load(Ordering::Relaxed) {
        panic!("test-injected startup worker panic before ready send");
    }
    let initialization_census = capture_initialization_census.then(|| {
        let seed = match config.initialization {
            GenotypeEpochInitialization::CurrentDemography { seed } => seed,
            GenotypeEpochInitialization::SyntheticStress => {
                panic!("initialization census is defined only for CurrentDemography")
            }
        };
        Box::new(shard.initialization_census(seed))
    });
    let initialization_state = capture_comparison_identity.then(|| {
        assert!(matches!(
            config.initialization,
            GenotypeEpochInitialization::CurrentDemography { .. }
        ));
        Box::new(shard.initialization_state_artifact(config.people))
    });
    let _ = ready.send(WorkerStartupReport {
        worker_id,
        initialization_census,
        initialization_state,
    });
    // Drop this sender after the sole startup report. If a peer exits before reporting,
    // the constructor can detect the missing report once all remaining senders drop, even
    // while healthy workers wait for commands.
    drop(ready);
    #[cfg(test)]
    let mut run_ordinal = 0usize;
    while let Ok(command) = rx.recv() {
        match command {
            WorkerCommand::Run {
                config,
                final_day,
                journeys,
                reply,
            } => {
                if let Some(day) = final_day {
                    // Install before shard.run initializes the calendar.
                    shard.microbiome_resistance_wheel.set_final_day(day);
                }
                shard.journeys = journeys.map(|s| Box::new(journeys::Sampler::new(s)));
                #[cfg(test)]
                {
                    run_ordinal += 1;
                    if worker_id == POST_DISPATCH_PANIC_WORKER_FOR_TEST.load(Ordering::Relaxed)
                        && run_ordinal == POST_DISPATCH_PANIC_RUN_ORDINAL.load(Ordering::Relaxed)
                    {
                        panic!("test-injected post-dispatch worker panic");
                    }
                }
                let _ = reply.send(shard.run(config));
            }
            WorkerCommand::Stop => break,
        }
    }
}

fn first_matching_local(global_start: usize, offset: usize, stride: usize) -> usize {
    let remainder = global_start % stride;
    if remainder <= offset {
        offset - remainder
    } else {
        stride - (remainder - offset)
    }
}

fn initial_microbiome_disruption(draw: u64) -> f64 {
    let unit = ((draw >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
    match draw % 100 {
        0 => 4.0 + unit * 14.0,
        1..=14 => unit * 4.0,
        _ => unit * 0.001,
    }
}

fn synthetic_age_days(age_bucket: usize, draw: u64) -> i32 {
    let (start, end) = match age_bucket {
        0 => (0, 365),
        1 => (365, 5 * 365),
        2 => (5 * 365, 18 * 365),
        3 => (18 * 365, 50 * 365),
        4 => (50 * 365, 70 * 365),
        _ => (70 * 365, 100 * 365),
    };
    start + (((draw >> 23) as u32 % (end - start) as u32) as i32)
}

#[inline(always)]
fn infection_growth_age_bucket(age_days: u32) -> usize {
    if age_days < 365 {
        0
    } else if age_days < 18 * 365 {
        1
    } else if age_days < 70 * 365 {
        2
    } else {
        3
    }
}

#[inline(always)]
fn decrement_u8(value: &mut u8) {
    debug_assert!(*value > 0);
    *value = value.saturating_sub(1);
}

/// Use the `13e99a3` microbiome compartment scope for the per-bacterium on-drug and
/// off-drug acquisition and clearance counters in `WorkerDailySummary`. This includes
/// Treponema and E. cloacae and excludes H. pylori. The general clinical reporting scope
/// differs.
fn daily_summary_bacteria_mask(program: &V3ScientificProgram) -> u64 {
    debug_assert!(program.bacteria_count() <= u64::BITS as usize);
    (0..program.bacteria_count()).fold(0u64, |mask, bacteria| {
        mask | (u64::from(program.has_microbiome_compartment(bacteria)) << bacteria)
    })
}

/// Classify a record for S24 under `13e99a3` only when its current level is strictly
/// above `INFECTION_EPS`. The carrier flag is reconciled with actual microbiome presence
/// before each stock update. The resistance flag tracks current profile positivity. Split
/// hospital and community counts by current care location, which can differ from the
/// acquisition setting.
#[derive(Clone, Copy, Debug, Default)]
struct InfectionContextClassification {
    above_eps: bool,
    carrier: bool,
    hospitalized: bool,
    resistant: bool,
}

#[inline]
fn classify_infection_context(
    infection: &InfectionSlab,
    record: usize,
    hospitalized: bool,
) -> InfectionContextClassification {
    let flags = infection.clinical_flags[record];
    InfectionContextClassification {
        above_eps: infection.level[record] > INFECTION_EPS,
        carrier: flags & INFECTION_CARRIER != 0,
        hospitalized,
        resistant: flags & INFECTION_ANY_RESISTANCE != 0,
    }
}

/// Add (`increment = true`) or remove (`increment = false`) one contribution to the six
/// context stocks. Under `13e99a3` only above-epsilon records count. `worker_id` must
/// identify the shard owning this person. Each owner writes only its own live row and
/// publication freezes that row for the epoch's commit.
#[inline]
fn adjust_infection_context_stocks(
    daily_summary_exchange: &DailySummaryExchange,
    worker_id: usize,
    bacteria: usize,
    class: InfectionContextClassification,
    increment: bool,
) {
    if !class.above_eps {
        return;
    }
    let adjust = |stock: DailyInfectionContextStock| {
        if increment {
            daily_summary_exchange.increment_infection_context_stock(worker_id, stock, bacteria);
        } else {
            daily_summary_exchange.decrement_infection_context_stock(worker_id, stock, bacteria);
        }
    };
    adjust(DailyInfectionContextStock::ActiveAboveEpsInfections);
    if class.carrier {
        adjust(DailyInfectionContextStock::CarrierInfections);
    }
    if class.hospitalized {
        adjust(DailyInfectionContextStock::CurrentlyHospitalizedInfections);
    }
    if class.resistant {
        adjust(DailyInfectionContextStock::ResistantInfections);
        if class.carrier {
            adjust(DailyInfectionContextStock::ResistantCarrierInfections);
        }
        if class.hospitalized {
            adjust(DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections);
        }
    }
}

#[inline]
fn mark_infection_any_resistance(
    daily_summary_exchange: &DailySummaryExchange,
    infection: &mut InfectionSlab,
    worker_id: usize,
    bacteria: usize,
    record: usize,
    above_eps: bool,
    hospitalized: bool,
) {
    debug_assert_eq!(
        infection.clinical_flags[record] & INFECTION_ANY_RESISTANCE,
        0
    );
    infection.clinical_flags[record] |= INFECTION_ANY_RESISTANCE;
    // The `13e99a3` resistance planes count only above-epsilon records, split by current
    // care location.
    if !above_eps {
        return;
    }
    daily_summary_exchange.increment_infection_context_stock(
        worker_id,
        DailyInfectionContextStock::ResistantInfections,
        bacteria,
    );
    if infection.clinical_flags[record] & INFECTION_CARRIER != 0 {
        daily_summary_exchange.increment_infection_context_stock(
            worker_id,
            DailyInfectionContextStock::ResistantCarrierInfections,
            bacteria,
        );
    }
    if hospitalized {
        daily_summary_exchange.increment_infection_context_stock(
            worker_id,
            DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections,
            bacteria,
        );
    }
}

#[inline(always)]
fn reconcile_infection_carriage_record(
    daily_summary_exchange: &DailySummaryExchange,
    infection: &mut InfectionSlab,
    worker_id: usize,
    bacteria: usize,
    record: usize,
    carrier: bool,
) {
    let flags = &mut infection.clinical_flags[record];
    let was_carrier = *flags & INFECTION_CARRIER != 0;
    if carrier == was_carrier {
        return;
    }

    // Keep the carrier flag aligned with actual microbiome presence for all records. Only
    // above-epsilon records move the `13e99a3` context stocks.
    let above_eps = infection.level[record] > INFECTION_EPS;
    if carrier {
        *flags |= INFECTION_CARRIER;
        if above_eps {
            daily_summary_exchange.increment_infection_context_stock(
                worker_id,
                DailyInfectionContextStock::CarrierInfections,
                bacteria,
            );
            if *flags & INFECTION_ANY_RESISTANCE != 0 {
                daily_summary_exchange.increment_infection_context_stock(
                    worker_id,
                    DailyInfectionContextStock::ResistantCarrierInfections,
                    bacteria,
                );
            }
        }
    } else {
        *flags &= !INFECTION_CARRIER;
        if above_eps {
            daily_summary_exchange.decrement_infection_context_stock(
                worker_id,
                DailyInfectionContextStock::CarrierInfections,
                bacteria,
            );
            if *flags & INFECTION_ANY_RESISTANCE != 0 {
                daily_summary_exchange.decrement_infection_context_stock(
                    worker_id,
                    DailyInfectionContextStock::ResistantCarrierInfections,
                    bacteria,
                );
            }
        }
    }
}

fn testing_summary_collection_enabled() -> bool {
    std::env::var("AMR_V3_COLLECT_TESTING_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn testing_summary_persistence_enabled() -> bool {
    std::env::var("AMR_V3_PERSIST_TESTING_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn infection_context_summary_collection_enabled() -> bool {
    std::env::var("AMR_V3_COLLECT_INFECTION_CONTEXT_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn infection_context_summary_persistence_enabled() -> bool {
    std::env::var("AMR_V3_PERSIST_INFECTION_CONTEXT_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn contextual_resistance_summary_collection_enabled() -> bool {
    std::env::var("AMR_V3_COLLECT_CONTEXTUAL_RESISTANCE_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn contextual_resistance_summary_persistence_enabled() -> bool {
    std::env::var("AMR_V3_PERSIST_CONTEXTUAL_RESISTANCE_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn genotype_detail_summary_collection_enabled() -> bool {
    std::env::var("AMR_V3_COLLECT_GENOTYPE_DETAIL_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn genotype_detail_summary_persistence_enabled() -> bool {
    std::env::var("AMR_V3_PERSIST_GENOTYPE_DETAIL_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn current_state_summary_collection_enabled() -> bool {
    std::env::var("AMR_V3_COLLECT_CURRENT_STATE_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

fn current_state_summary_persistence_enabled() -> bool {
    std::env::var("AMR_V3_PERSIST_CURRENT_STATE_SUMMARY")
        .map(|value| !matches!(value.as_str(), "" | "0" | "false" | "off"))
        .unwrap_or(true)
}

#[inline(always)]
fn increment_person_count(value: &mut u8, people: &mut usize) -> bool {
    let first = *value == 0;
    if first {
        *people += 1;
    }
    debug_assert!(*value < u8::MAX);
    *value = value.saturating_add(1);
    first
}

#[inline(always)]
fn record_sepsis_onset_person(
    value: &mut u8,
    people: &mut usize,
    daily_summary: &mut WorkerDailySummary,
    starts_episode: bool,
) {
    // Always restore the active stock, even if B07 has no new incident case.
    if increment_person_count(value, people) && starts_episode {
        daily_summary.add_scalar(DailyScalar::SepsisEpisodeOnsetPeopleCount, 1);
    }
}

/// Retained only for the two deferred infections and the baseline with
/// clinical progression disabled.
/// In v1 `is_under_medical_care` (rules/mod.rs:2270), a person qualifies for supportive
/// care if hospitalized, currently taking any antibiotic, or carrying any identified
/// infection strictly above `INFECTION_EPS`. The drug or identified infection may concern
/// a different bacterium from the one causing sepsis. Hospitalization also contributes
/// separately to onset risk.
///
/// Evaluate this predicate at both observation points. Onset uses the state before
/// same-day treatment changes. Mortality uses the state afterward, so it must recompute
/// the predicate.
#[inline]
fn is_under_medical_care(
    hospitalized: bool,
    on_any_current_drug: bool,
    identified_active_infection: bool,
) -> bool {
    hospitalized || on_any_current_drug || identified_active_infection
}

#[inline(always)]
fn decrement_person_count(value: &mut u8, people: &mut usize) {
    decrement_u8(value);
    if *value == 0 {
        debug_assert!(*people > 0);
        *people = people.saturating_sub(1);
    }
}

#[inline(always)]
fn mark_person_once(person: usize, marked: &mut [u8], people: &mut Vec<u32>) {
    if marked[person] == 0 {
        marked[person] = 1;
        people.push(person as u32);
    }
}

fn initial_microbiome_mask(draw: u64, bacteria_idx: usize, mechanism_count: usize) -> u64 {
    let prevalence = match bacteria_idx {
        5 => 23,
        2 | 6 | 8 | 18 | 23 | 32 | 34 | 38 => 6,
        _ => 1,
    };
    if draw % 100 >= prevalence {
        return 0;
    }
    let width = mechanism_count.min(64);
    let first = 1u64 << ((draw >> 9) as usize % width);
    let second = 1u64 << ((draw >> 27) as usize % width);
    if draw & (1 << 55) == 0 {
        first
    } else {
        first | second
    }
}

// Same production compiler as the default tree, with the reviewed input values.
#[cfg(test)]
pub(crate) fn reference_compiled_tree_for_test(
) -> crate::engine_v3::compiled_identity::CompiledScientificProgramDigestTree {
    let store = crate::config::reference_inputs_for_test();
    CompiledScientificPrograms::from_store(store, 1, 0.5, 1)
        .compiled_identity(store.matched_baseline_identity_sha256())
}

#[cfg(test)]
mod tests;
