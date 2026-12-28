//! Native population simulation. Workers own partition state during a run.
//! The full_horizon module coordinates the run and its output contracts.

/// Workers signal failure on exit or when dispatch, reply or teardown fails.
/// Peers check this relaxed atomic at epoch and exchange waits so a failed
/// generation cannot stall them indefinitely. The acquisition loop never polls it.
#[derive(Clone, Debug)]
pub(crate) struct FaultSignal(std::sync::Arc<std::sync::atomic::AtomicBool>);

impl FaultSignal {
    pub(crate) fn new() -> Self {
        Self(std::sync::Arc::new(std::sync::atomic::AtomicBool::new(
            false,
        )))
    }

    pub(crate) fn set(&self) {
        self.0.store(true, std::sync::atomic::Ordering::Relaxed);
    }

    #[inline]
    pub(crate) fn is_set(&self) -> bool {
        self.0.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Panics when the terminal-failure signal is set; called only from
    /// coordination waits, where continuing would wait forever for a dead
    /// generation. The panicking worker's own exit guard re-signals
    /// (idempotent), and `GenotypeEpochRuntime::Drop` ignores the join error.
    #[inline]
    pub(crate) fn abort_if_set(&self, wait: &'static str) {
        if self.is_set() {
            panic!("v3 genotype worker aborting at {wait}: a peer worker failed this generation");
        }
    }
}

/// Signal every worker exit, including panics, so coordination waits and
/// the reply path can detect a missing worker without a timeout.
pub(crate) struct WorkerExitGuard(pub(crate) FaultSignal);

impl Drop for WorkerExitGuard {
    fn drop(&mut self) {
        self.0.set();
    }
}

pub mod acquisition;
pub mod affinity;
#[cfg(feature = "v3-b17-mode-observer")]
pub(crate) mod b17_mode_observer;
pub(crate) mod bone_joint;
pub mod care;
pub(crate) mod cdi;
pub mod clinical;
mod clinical_episode;
pub mod comparison_identity;
pub mod compiled_identity;
pub mod current_state;
pub mod daily_summary;
pub mod demography;
pub mod full_horizon;
pub mod full_output;
pub mod genotype;
pub mod genotype_epoch;
mod hgt_donor_index;
mod hgt_sampler;
pub mod lifecycle;
mod microbiome_lifecycle;
mod microbiome_store;
pub mod mortality;
mod owner_arena;
pub mod person_infection;
pub mod post_infection;
pub mod profile_reservoir;
pub mod regional_resistance_output;
pub mod resistance;
mod resistant_case_fatality;
pub mod rng;
pub mod science;
pub mod scoped_death_output;
pub mod state;
pub(crate) mod sti;
pub mod syndrome;
pub mod testing;

// Cross-cutting checks for parameter use and output equivalence.
#[cfg(test)]
mod eq01_residual_tests;
pub mod treatment;

pub use acquisition::{
    AcquisitionEnvelopeTable, AcquisitionEvent, AcquisitionGenerationReport,
    AcquisitionPersonContext, AcquisitionPopulation, AcquisitionProgram,
    ACQUISITION_AGE_BUCKET_COUNT, ACQUISITION_CONTEXT_COUNT, ACQUISITION_REGION_COUNT,
};
pub use comparison_identity::{
    V3BaselineProcessContract, V3MatchedBaselineComparisonIdentity,
    V1_FULL_CANDIDATE_PRESENT_COLUMNS, V1_FULL_CONTRACT_ZERO_COLUMNS,
    V1_FULL_DERIVED_PRESENT_COLUMNS, V1_V3_FULL_FIELD_MAPPING_SHA256,
    V1_V3_INITIALIZED_PERSON_PROJECTION_SCHEMA_VERSION, V3_COMPARISON_BINDING_SCHEMA_VERSION,
    V3_FULL_OUTPUT_OBSERVATION_BOUNDARY, V3_FULL_OUTPUT_OBSERVATION_SCHEMA_VERSION,
    V3_INITIALIZED_STATE_INITIALIZER, V3_INITIALIZED_STATE_OBSERVATION_BOUNDARY,
    V3_INITIALIZED_STATE_SCHEDULER_BOUNDARY, V3_INITIALIZED_STATE_SCHEMA_VERSION,
};
pub use daily_summary::{
    DailyActivityField, DailyActivitySummaryLayout, DailyActivitySummaryLog,
    DailyActivitySummaryRow, DailyBacteriaCount, DailyCurrentStateField,
    DailyCurrentStateSummaryLayout, DailyCurrentStateSummaryLog, DailyCurrentStateSummaryRow,
    DailyGenotypeDetailSummaryLayout, DailyGenotypeDetailSummaryLog, DailyGenotypeDetailSummaryRow,
    DailyInfectionContextField, DailyInfectionContextSummaryLayout,
    DailyInfectionContextSummaryLog, DailyInfectionContextSummaryRow, DailyResistanceSummaryLayout,
    DailyResistanceSummaryLog, DailyResistanceSummaryRow, DailyScalar, DailySummaryLayout,
    DailySummaryLog, DailySummaryRow, DailySyndromeCount, DailyTestingField,
    DailyTestingSummaryLayout, DailyTestingSummaryLog, DailyTestingSummaryRow,
    DailyTrailingWindowCount, V1_OUTPUT_AGE_GROUP_COUNT, V1_OUTPUT_REGION_COUNT,
    V1_OUTPUT_SYNDROME_COUNT,
};
pub use demography::{
    CurrentDemographyInitializationCensus, GenotypeEpochInitialization,
    INITIALIZATION_CENSUS_AGE_BANDS, INITIALIZATION_CENSUS_IMMUNODEFICIENCY_AGE_BANDS,
    INITIALIZATION_CENSUS_IMMUNODEFICIENCY_STATE_ORDER, INITIALIZATION_CENSUS_REGION_ORDER,
};
pub use full_output::{
    canonical_current_v1_full_header_line, canonical_v1_full_header_line, V3FullOutputArtifact,
    V3FullOutputAttestation, V3FullOutputCoverageAttestation, V3FullOutputCoverageExpectation,
    V3FullOutputError, V3FullOutputIdentity, V3FullOutputRow, V3FullOutputSources,
    CURRENT_V1_DIAGNOSTIC_COLLECTION_COLUMN, CURRENT_V1_FULL_COLUMN_COUNT,
    CURRENT_V1_FULL_HEADER_SHA256, CURRENT_V1_FULL_SCHEMA_VERSION,
    CURRENT_V1_REGIONAL_COLLECTION_COLUMN, V1_FULL_COMPAT_BACTERIA_COUNT,
    V1_FULL_COMPAT_COLUMN_COUNT, V1_FULL_COMPAT_DRUG_COUNT, V1_FULL_COMPAT_HEADER_SHA256,
    V1_FULL_COMPAT_MECHANISM_COUNT, V1_FULL_COMPAT_SCHEMA_VERSION,
};
pub use genotype::{
    GenotypeProfileId, ResistanceCompartment, ResistanceGenotypeSummary, ResistanceGenotypeTable,
};
pub use genotype_epoch::{
    matched_baseline_runtime_config, GenotypeEpochRunConfig, GenotypeEpochRunReport,
    GenotypeEpochRuntime, GenotypeEpochRuntimeConfig, GenotypeEpochWorkerReport,
};
pub use profile_reservoir::{
    ProfileObservation, ProfileReservoirExchange, MAX_PROFILES_PER_RESERVOIR_SLOT,
    PROFILE_RESERVOIR_REGION_COUNT,
};
pub use rng::{counter_u64, splitmix64, CounterRngKey};
pub use science::V3ScientificProgram;
pub use state::AlignedColumn;
pub use syndrome::SyndromeAcquisitionProgram;
