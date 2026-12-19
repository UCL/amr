//! Canonical identity binding for the first fair v1/v3 comparison boundary.
//!
//! This module observes logical initialized state, not Rust layout.  Shards
//! hash fixed global-person chunks, so worker count and partition boundaries
//! do not change the identity.  The special observation constructor pays the
//! scan cost; ordinary model construction does not.

use crate::engine_v3::demography::CurrentDemographyInitializationCensus;
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;

pub const V3_INITIALIZED_STATE_SCHEMA_VERSION: &str = "amr.v3-initialized-state.v1";
pub const V3_COMPARISON_BINDING_SCHEMA_VERSION: &str = "amr.v3-comparison-binding.v1";
pub const V3_FULL_OUTPUT_OBSERVATION_SCHEMA_VERSION: &str = "amr.v3-full-output-observation.v1";
pub const V1_V3_INITIALIZED_PERSON_PROJECTION_SCHEMA_VERSION: &str =
    "amr.v1-v3-initialized-person-projection.v1";
pub const V3_INITIALIZED_STATE_OBSERVATION_BOUNDARY: &str = "post-constructor-pre-first-run";
pub const V3_INITIALIZED_STATE_SCHEDULER_BOUNDARY: &str = "run-timeline-lazy-uninitialized";
pub const V3_INITIALIZED_STATE_INITIALIZER: &str = "current-demography-counter-keyed";
pub const V3_FULL_OUTPUT_OBSERVATION_BOUNDARY: &str = "post-rule-retained-day";
pub const V1_V3_FULL_FIELD_MAPPING_SHA256: &str =
    "319215f60fe611b1bd16442570741e933aecc0dafc21c14f0e6627183f4f397c";
pub const V1_FULL_CANDIDATE_PRESENT_COLUMNS: u64 = 26_100;
pub const V1_FULL_DERIVED_PRESENT_COLUMNS: u64 = 2_607;
pub const V1_FULL_CONTRACT_ZERO_COLUMNS: u64 = 4_495;

pub(crate) const INITIALIZED_STATE_CHUNK_PEOPLE: usize = 8_192;
pub(crate) const INITIALIZED_PERSON_RECORD_BYTES: usize = 96;
const INITIALIZED_PERSON_RECORD_SCHEMA: &[u8] = b"amr.v3-initialized-person-record.v1";
const INITIALIZED_CHUNK_SCHEMA: &[u8] = b"amr.v3-initialized-state-chunk.v1";

/// Every persistent `GenotypeShard` field is classified here.  The independent
/// validator compares this inventory with the Rust struct, so adding a field
/// requires an explicit initialized-state decision instead of silently
/// escaping the comparison boundary.
pub(crate) const GENOTYPE_SHARD_FIELD_CLASSIFICATION: &[(&str, &str)] = &[
    ("worker_id", "partition-framing"),
    ("affinity", "replaceable-mechanics"),
    ("global_start", "partition-framing"),
    ("people", "partition-framing"),
    ("microbiomes", "scientific-state"),
    ("infections", "scientific-state"),
    ("person_infections", "derived-index"),
    ("microbiome_clearance_program", "compiled-program"),
    (
        "microbiome_acquisition_clearance_probabilities",
        "compiled-program",
    ),
    ("microbiome_clearance_wheel", "event-scheduler"),
    ("microbiome_clearance_initialized", "event-scheduler"),
    ("microbiome_due_pairs", "transient-scratch"),
    ("microbiome_resistance_wheel", "event-scheduler"),
    ("microbiome_resistance_initialized", "event-scheduler"),
    ("microbiome_resistance_due_pairs", "transient-scratch"),
    ("microbiome_dynamic_people", "derived-index"),
    ("microbiome_dynamic_scratch", "transient-scratch"),
    ("microbiome_dynamic_words", "derived-index"),
    ("microbiome_new_pairs", "transient-scratch"),
    ("microbiome_resistance_context_by_person", "event-scheduler"),
    ("microbiome_resistance_dirty_pairs", "transient-scratch"),
    ("hgt_state_scratch", "transient-scratch"),
    ("hgt_candidate_people_scratch", "transient-scratch"),
    ("hgt_donor_index", "derived-index"),
    ("hgt_phase_transaction_open", "phase-state"),
    ("hgt_buffered_index_updates", "phase-state"),
    ("hgt_phase_carriage_raises", "phase-state"),
    ("hgt_forced_candidate_positions_for_test", "test-only"),
    ("hgt_live_donor_lookup_for_test", "test-only"),
    ("hgt_candidate_scratch_high_water_for_test", "test-only"),
    (
        "hgt_candidate_scratch_capacity_high_water_for_test",
        "test-only",
    ),
    ("hgt_buffered_index_high_water_for_test", "test-only"),
    ("hgt_buffered_capacity_high_water_for_test", "test-only"),
    ("hgt_carriage_raises_high_water_for_test", "test-only"),
    ("snapshot_rebuild_sites", "test-only"),
    ("treatments", "scientific-state"),
    ("clinical_episode_outputs", "output-state"),
    ("microbiome_disruption_input_by_person", "scientific-state"),
    ("post_infection_evaluations", "scientific-state"),
    ("age_days_at_anchor_by_person", "scientific-state"),
    ("age_anchor_day", "event-scheduler"),
    ("alive_by_person", "scientific-state"),
    ("hospitalized_at_activation_by_person", "scientific-state"),
    ("male_by_person", "scientific-state"),
    ("death_day_by_person", "scientific-state"),
    ("death_cause_by_person", "scientific-state"),
    ("region_living_by_person", "scientific-state"),
    ("immunodeficient_by_person", "scientific-state"),
    ("age_transition_scheduler", "event-scheduler"),
    ("birth_calendar", "event-scheduler"),
    ("birth_scratch", "transient-scratch"),
    ("birth_vaccination_due", "event-scheduler"),
    ("immunodeficiency_scheduler", "event-scheduler"),
    ("travel_population", "scientific-state"),
    ("lifecycle_changed_people", "transient-scratch"),
    ("perceived_penicillin_allergy_by_person", "scientific-state"),
    ("active_infections_by_person", "derived-state"),
    ("active_above_eps_infections_by_person", "derived-state"),
    ("active_clinical_infections_by_person", "derived-state"),
    ("current_state", "output-state"),
    ("syndrome_primary_transition_scratch", "transient-scratch"),
    (
        "syndrome_primary_transition_len_high_water_for_test",
        "test-only",
    ),
    (
        "syndrome_primary_transition_capacity_high_water_for_test",
        "test-only",
    ),
    ("symptomatic_infections_by_person", "derived-state"),
    ("identified_infections_by_person", "derived-state"),
    ("sepsis_infections_by_person", "derived-state"),
    ("severe_symptomatic_infections_by_person", "derived-state"),
    ("serious_resistance_infections_by_person", "derived-state"),
    ("discharge_blocking_drugs_by_person", "derived-state"),
    ("treatment_failure_history", "scientific-state"),
    ("symptomatic_people", "derived-state"),
    ("sepsis_people", "derived-state"),
    ("alive_people", "derived-state"),
    ("unborn_people", "derived-state"),
    ("clinically_infected_people", "derived-state"),
    ("immunodeficient_people", "derived-state"),
    ("symptomatic_records_by_bacteria", "derived-state"),
    ("sepsis_records_by_bacteria", "derived-state"),
    ("care_dirty_by_person", "transient-scratch"),
    ("care_dirty_people", "transient-scratch"),
    ("treatment_context_dirty_by_person", "transient-scratch"),
    ("treatment_context_dirty_people", "transient-scratch"),
    ("toxicity_dirty_by_person", "transient-scratch"),
    ("toxicity_dirty_people", "transient-scratch"),
    ("treatment_initiation_index", "derived-index"),
    ("treatment_candidate_scratch", "transient-scratch"),
    ("treatment_score_scratch", "transient-scratch"),
    ("treatment_weight_scratch", "transient-scratch"),
    ("treatment_active_scratch", "transient-scratch"),
    ("resistance_exposure_scratch", "transient-scratch"),
    (
        "microbiome_progression_exposure_scratch",
        "transient-scratch",
    ),
    ("treatment_infection_scratch", "transient-scratch"),
    ("infection_genotypes", "derived-state"),
    ("microbiome_genotypes", "derived-state"),
    ("infection_mechanism_tracker", "derived-state"),
    ("pre_rule_mechanism_counts", "output-state"),
    ("infection_summary", "output-state"),
    ("microbiome_summary", "output-state"),
    ("activity_sum_by_bacteria", "output-state"),
    ("max_activity_sum_by_bacteria", "output-state"),
    ("pure_activity_sum_by_bacteria", "output-state"),
    ("max_pure_activity_sum_by_bacteria", "output-state"),
    ("potential_activity_sum_by_bacteria", "output-state"),
    ("max_potential_activity_sum_by_bacteria", "output-state"),
    ("identified_records_by_bacteria", "output-state"),
    ("resistance_tested_records_by_bacteria", "output-state"),
    (
        "pre_rule_testing_identified_records_by_bacteria",
        "output-state",
    ),
    (
        "pre_rule_testing_resistance_tested_records_by_bacteria",
        "output-state",
    ),
    ("pre_rule_diagnostic_records", "output-state"),
    ("immune_clearance", "science-switch"),
    ("steady_state_clearance_replacement", "science-switch"),
    ("acquisition_events", "science-switch"),
    ("forced_microbiome_events_for_test", "test-only"),
    ("forced_infection_events_for_test", "test-only"),
    (
        "acquisition_direct_microbiome_commit_override_for_test",
        "test-only",
    ),
    ("acquisition_decomposition", "replaceable-mechanics"),
    ("acquisition_cross_group_avx512", "replaceable-mechanics"),
    ("acquisition_vector_candidates", "replaceable-mechanics"),
    (
        "acquisition_native_traversal_avx512",
        "replaceable-mechanics",
    ),
    ("acquisition_quad_traversal_avx512", "replaceable-mechanics"),
    (
        "acquisition_canonical_group_snapshot",
        "replaceable-mechanics",
    ),
    (
        "acquisition_native_postprocess_avx512",
        "replaceable-mechanics",
    ),
    (
        "acquisition_native_full_evaluation",
        "replaceable-mechanics",
    ),
    ("acquisition_stage_timing", "instrumentation"),
    ("deferred_carrier_reconciliation", "replaceable-mechanics"),
    ("native_carrier_reconciliation", "replaceable-mechanics"),
    ("native_carrier_min_records", "replaceable-mechanics"),
    ("epoch_exchange_lookahead", "replaceable-mechanics"),
    ("ratchet_writer_moved_for_test", "test-only"),
    ("pipelined_partitioned_summary", "replaceable-mechanics"),
    ("acquisition_clearance_lower_bound", "replaceable-mechanics"),
    ("microbiome_clearance", "science-switch"),
    ("clinical_progression", "science-switch"),
    ("testing", "science-switch"),
    ("collect_testing_summary", "output-state"),
    ("hospitalization", "science-switch"),
    ("clearance_scratch", "transient-scratch"),
    ("down_crossed_scratch", "transient-scratch"),
    ("diagnostics", "scientific-state"),
    ("acquisition_population", "derived-index"),
    ("care_population", "derived-index"),
    ("mortality_population", "derived-index"),
    ("acute_mortality", "transient-scratch"),
    ("toxicity_mortality", "derived-index"),
    ("mortality_candidate_scratch", "transient-scratch"),
    ("mortality_death_scratch", "transient-scratch"),
    ("hospital_admission_events", "transient-scratch"),
    ("hospital_discharge_scratch", "transient-scratch"),
    ("pre_rule_profile_observations", "output-state"),
    ("microbiome_acquisition_events", "transient-scratch"),
    ("microbiome_acquisition_masks", "transient-scratch"),
    ("microbiome_acquisition_native_scratch", "transient-scratch"),
    ("microbiome_acquisition_on_drug_words", "transient-scratch"),
    (
        "microbiome_acquisition_summary_preaggregated",
        "phase-state",
    ),
    ("pending_microbiome_acquisitions", "phase-state"),
    ("infection_acquisition_events", "transient-scratch"),
    ("acquisition_program", "compiled-program"),
    ("acquisition_envelopes", "replaceable-mechanics"),
    ("acquisition_decomposition_bounds", "replaceable-mechanics"),
    ("profile_exchange", "runtime-exchange"),
    ("syndrome_program", "compiled-program"),
    ("clinical_program", "compiled-program"),
    ("testing_program", "compiled-program"),
    ("care_program", "compiled-program"),
    ("treatment_program", "compiled-program"),
    ("resistance_program", "compiled-program"),
    ("mortality_program", "compiled-program"),
    ("lifecycle_program", "compiled-program"),
    ("profile_reclaim_stride", "replaceable-mechanics"),
    ("summary_exchange", "runtime-exchange"),
    ("daily_summary", "output-state"),
    ("daily_summary_exchange", "runtime-exchange"),
    ("epoch_exchange_barrier", "replaceable-mechanics"),
    ("pipelined_epoch_exchange", "replaceable-mechanics"),
    ("program", "compiled-program"),
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct V3BaselineProcessContract {
    pub immune_clearance: bool,
    pub steady_state_clearance_replacement: bool,
    pub acquisition_events: bool,
    pub microbiome_clearance: bool,
    pub clinical_progression: bool,
    pub diagnostic_testing: bool,
    pub hospitalization: bool,
}

impl V3BaselineProcessContract {
    fn bits(self) -> u8 {
        u8::from(self.immune_clearance)
            | (u8::from(self.steady_state_clearance_replacement) << 1)
            | (u8::from(self.acquisition_events) << 2)
            | (u8::from(self.microbiome_clearance) << 3)
            | (u8::from(self.clinical_progression) << 4)
            | (u8::from(self.diagnostic_testing) << 5)
            | (u8::from(self.hospitalization) << 6)
    }
}

#[derive(Clone, Debug)]
pub(crate) enum InitializedStateChunkPayload {
    Complete { digest: [u8; 32], records: Vec<u8> },
    Fragment(Vec<u8>),
}

#[derive(Clone, Debug)]
pub(crate) struct InitializedStateChunkPart {
    pub chunk: usize,
    pub first_global_person: usize,
    pub people: usize,
    pub payload: InitializedStateChunkPayload,
}

#[derive(Clone, Debug)]
pub(crate) struct InitializedStateShardArtifact {
    pub global_start: usize,
    pub people: usize,
    pub chunks: Vec<InitializedStateChunkPart>,
    pub current_state_output_row: Vec<u64>,
    pub logical_state_flags: u64,
    pub logical_state_counts: Vec<u64>,
}

pub(crate) struct InitializedStateShardBuilder {
    global_start: usize,
    total_population: usize,
    next_global_person: usize,
    chunk: Option<usize>,
    fragment_start: usize,
    fragment_people: usize,
    fragment_bytes: Vec<u8>,
    chunks: Vec<InitializedStateChunkPart>,
}

impl InitializedStateShardBuilder {
    pub(crate) fn new(global_start: usize, people: usize, total_population: usize) -> Self {
        assert!(global_start <= total_population);
        assert!(people <= total_population - global_start);
        Self {
            global_start,
            total_population,
            next_global_person: global_start,
            chunk: None,
            fragment_start: global_start,
            fragment_people: 0,
            fragment_bytes: Vec::new(),
            chunks: Vec::new(),
        }
    }

    pub(crate) fn push(&mut self, global_person: usize, record: &[u8]) {
        assert_eq!(global_person, self.next_global_person);
        assert_eq!(record.len(), INITIALIZED_PERSON_RECORD_BYTES);
        let chunk = global_person / INITIALIZED_STATE_CHUNK_PEOPLE;
        if self.chunk.is_some_and(|current| current != chunk) {
            self.flush();
        }
        if self.chunk.is_none() {
            self.chunk = Some(chunk);
            self.fragment_start = global_person;
        }
        self.fragment_bytes.extend_from_slice(record);
        self.fragment_people += 1;
        self.next_global_person += 1;
    }

    fn flush(&mut self) {
        let Some(chunk) = self.chunk.take() else {
            return;
        };
        let expected_start = chunk * INITIALIZED_STATE_CHUNK_PEOPLE;
        let expected_end =
            (expected_start + INITIALIZED_STATE_CHUNK_PEOPLE).min(self.total_population);
        let expected_people = expected_end - expected_start;
        let payload =
            if self.fragment_start == expected_start && self.fragment_people == expected_people {
                let records = std::mem::take(&mut self.fragment_bytes);
                InitializedStateChunkPayload::Complete {
                    digest: hash_initialized_chunk(expected_start, expected_people, &records),
                    records,
                }
            } else {
                InitializedStateChunkPayload::Fragment(std::mem::take(&mut self.fragment_bytes))
            };
        self.chunks.push(InitializedStateChunkPart {
            chunk,
            first_global_person: self.fragment_start,
            people: self.fragment_people,
            payload,
        });
        self.fragment_people = 0;
        self.fragment_bytes.clear();
    }

    pub(crate) fn finish(
        mut self,
        current_state_output_row: Vec<u64>,
        logical_state_flags: u64,
        logical_state_counts: Vec<u64>,
    ) -> InitializedStateShardArtifact {
        self.flush();
        InitializedStateShardArtifact {
            global_start: self.global_start,
            people: self.next_global_person - self.global_start,
            chunks: self.chunks,
            current_state_output_row,
            logical_state_flags,
            logical_state_counts,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct V3MatchedBaselineComparisonIdentity {
    source_identity_sha256: [u8; 32],
    compiled_program_root_sha256: [u8; 32],
    initialized_state_root_sha256: [u8; 32],
    full_output_observation_sha256: [u8; 32],
    binding_root_sha256: [u8; 32],
    population: u64,
    initialization_seed: u64,
    chunk_count: u64,
    current_state_output_cells: u64,
    process_contract_bits: u8,
    initialized_person_records: Vec<u8>,
    state_manifest_bytes: Vec<u8>,
    output_manifest_bytes: Vec<u8>,
    binding_manifest_bytes: Vec<u8>,
}

impl V3MatchedBaselineComparisonIdentity {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        source_identity_sha256: [u8; 32],
        compiled_program_root_sha256: [u8; 32],
        process_contract: V3BaselineProcessContract,
        census: &CurrentDemographyInitializationCensus,
        shards: Vec<InitializedStateShardArtifact>,
    ) -> Self {
        let population =
            usize::try_from(census.population).expect("initialized-state population exceeds usize");
        let (
            chunk_digests,
            initialized_person_records,
            current_state_output_row,
            logical_state_flags,
            logical_state_counts,
        ) = merge_shards(population, shards);
        let classification_sha256 = field_classification_sha256();

        let mut state_manifest_bytes = Vec::new();
        append_bytes(
            &mut state_manifest_bytes,
            V3_INITIALIZED_STATE_SCHEMA_VERSION.as_bytes(),
        );
        append_bytes(
            &mut state_manifest_bytes,
            V3_INITIALIZED_STATE_OBSERVATION_BOUNDARY.as_bytes(),
        );
        append_bytes(
            &mut state_manifest_bytes,
            V3_INITIALIZED_STATE_SCHEDULER_BOUNDARY.as_bytes(),
        );
        append_bytes(
            &mut state_manifest_bytes,
            V3_INITIALIZED_STATE_INITIALIZER.as_bytes(),
        );
        state_manifest_bytes.extend_from_slice(&source_identity_sha256);
        state_manifest_bytes.extend_from_slice(&compiled_program_root_sha256);
        state_manifest_bytes.extend_from_slice(&census.population.to_be_bytes());
        state_manifest_bytes.extend_from_slice(&census.seed.to_be_bytes());
        state_manifest_bytes.push(process_contract.bits());
        state_manifest_bytes.extend_from_slice(&classification_sha256);
        state_manifest_bytes.extend_from_slice(
            &u64::try_from(INITIALIZED_PERSON_RECORD_BYTES)
                .expect("record width exceeds u64")
                .to_be_bytes(),
        );
        state_manifest_bytes.extend_from_slice(
            &u64::try_from(INITIALIZED_STATE_CHUNK_PEOPLE)
                .expect("chunk width exceeds u64")
                .to_be_bytes(),
        );
        append_census(&mut state_manifest_bytes, census);
        state_manifest_bytes.extend_from_slice(
            &u64::try_from(chunk_digests.len())
                .expect("chunk count exceeds u64")
                .to_be_bytes(),
        );
        for (start, people, digest) in &chunk_digests {
            state_manifest_bytes.extend_from_slice(
                &u64::try_from(*start)
                    .expect("chunk start exceeds u64")
                    .to_be_bytes(),
            );
            state_manifest_bytes.extend_from_slice(
                &u64::try_from(*people)
                    .expect("chunk population exceeds u64")
                    .to_be_bytes(),
            );
            state_manifest_bytes.extend_from_slice(digest);
        }
        state_manifest_bytes.extend_from_slice(
            &u64::try_from(current_state_output_row.len())
                .expect("current-state row width exceeds u64")
                .to_be_bytes(),
        );
        for value in &current_state_output_row {
            state_manifest_bytes.extend_from_slice(&value.to_be_bytes());
        }
        state_manifest_bytes.extend_from_slice(&logical_state_flags.to_be_bytes());
        state_manifest_bytes.extend_from_slice(&(logical_state_counts.len() as u64).to_be_bytes());
        for value in &logical_state_counts {
            state_manifest_bytes.extend_from_slice(&value.to_be_bytes());
        }
        let initialized_state_root_sha256 = sha256(&state_manifest_bytes);

        let output_manifest_bytes = full_output_observation_manifest();
        let full_output_observation_sha256 = sha256(&output_manifest_bytes);

        let mut binding_manifest_bytes = Vec::new();
        append_bytes(
            &mut binding_manifest_bytes,
            V3_COMPARISON_BINDING_SCHEMA_VERSION.as_bytes(),
        );
        binding_manifest_bytes.extend_from_slice(&source_identity_sha256);
        binding_manifest_bytes.extend_from_slice(&compiled_program_root_sha256);
        binding_manifest_bytes.extend_from_slice(&initialized_state_root_sha256);
        binding_manifest_bytes.extend_from_slice(&full_output_observation_sha256);
        let binding_root_sha256 = sha256(&binding_manifest_bytes);

        Self {
            source_identity_sha256,
            compiled_program_root_sha256,
            initialized_state_root_sha256,
            full_output_observation_sha256,
            binding_root_sha256,
            population: census.population,
            initialization_seed: census.seed,
            chunk_count: chunk_digests.len() as u64,
            current_state_output_cells: current_state_output_row.len() as u64,
            process_contract_bits: process_contract.bits(),
            initialized_person_records,
            state_manifest_bytes,
            output_manifest_bytes,
            binding_manifest_bytes,
        }
    }

    pub fn source_identity_sha256(&self) -> [u8; 32] {
        self.source_identity_sha256
    }

    pub fn source_identity_sha256_hex(&self) -> String {
        hex_sha256(&self.source_identity_sha256)
    }

    pub fn compiled_program_root_sha256(&self) -> [u8; 32] {
        self.compiled_program_root_sha256
    }

    pub fn compiled_program_root_sha256_hex(&self) -> String {
        hex_sha256(&self.compiled_program_root_sha256)
    }

    pub fn initialized_state_root_sha256(&self) -> [u8; 32] {
        self.initialized_state_root_sha256
    }

    pub fn initialized_state_root_sha256_hex(&self) -> String {
        hex_sha256(&self.initialized_state_root_sha256)
    }

    pub fn full_output_observation_sha256(&self) -> [u8; 32] {
        self.full_output_observation_sha256
    }

    pub fn full_output_observation_sha256_hex(&self) -> String {
        hex_sha256(&self.full_output_observation_sha256)
    }

    pub fn binding_root_sha256(&self) -> [u8; 32] {
        self.binding_root_sha256
    }

    pub fn binding_root_sha256_hex(&self) -> String {
        hex_sha256(&self.binding_root_sha256)
    }

    pub fn population(&self) -> u64 {
        self.population
    }

    pub fn initialization_seed(&self) -> u64 {
        self.initialization_seed
    }

    pub fn chunk_count(&self) -> u64 {
        self.chunk_count
    }

    pub fn current_state_output_cells(&self) -> u64 {
        self.current_state_output_cells
    }

    pub fn process_contract_bits(&self) -> u8 {
        self.process_contract_bits
    }

    #[cfg(test)]
    pub(crate) fn write_new_initialized_person_projection_for_test(
        &self,
        output: &std::path::Path,
    ) {
        use std::io::Write as _;

        assert_eq!(
            self.initialized_person_records.len(),
            self.population as usize * INITIALIZED_PERSON_RECORD_BYTES
        );
        let mut artifact = Vec::with_capacity(self.initialized_person_records.len() + 128);
        append_bytes(
            &mut artifact,
            V1_V3_INITIALIZED_PERSON_PROJECTION_SCHEMA_VERSION.as_bytes(),
        );
        artifact.extend_from_slice(&self.population.to_be_bytes());
        artifact.extend_from_slice(&self.initialization_seed.to_be_bytes());
        artifact.extend_from_slice(&(INITIALIZED_PERSON_RECORD_BYTES as u64).to_be_bytes());
        artifact.extend_from_slice(&self.population.to_be_bytes());
        artifact.extend_from_slice(&self.initialized_person_records);

        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)
            .unwrap_or_else(|error| panic!("cannot create {}: {error}", output.display()));
        file.write_all(&artifact)
            .unwrap_or_else(|error| panic!("cannot write {}: {error}", output.display()));
        file.sync_all()
            .unwrap_or_else(|error| panic!("cannot sync {}: {error}", output.display()));
    }

    #[cfg(test)]
    pub(crate) fn write_new_artifact_directory_for_test(&self, output: &std::path::Path) {
        use std::fmt::Write as _;
        use std::io::Write as _;

        std::fs::create_dir(output)
            .expect("comparison-identity artifact directory must be new and creatable");
        let write_new = |path: &std::path::Path, bytes: &[u8]| {
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap_or_else(|error| panic!("cannot create {}: {error}", path.display()));
            file.write_all(bytes)
                .unwrap_or_else(|error| panic!("cannot write {}: {error}", path.display()));
            file.sync_all()
                .unwrap_or_else(|error| panic!("cannot sync {}: {error}", path.display()));
        };
        write_new(
            &output.join("initialized-state.bin"),
            &self.state_manifest_bytes,
        );
        write_new(
            &output.join("full-output-observation.bin"),
            &self.output_manifest_bytes,
        );
        write_new(
            &output.join("comparison-binding.bin"),
            &self.binding_manifest_bytes,
        );

        let mut classification = String::new();
        for &(field, class) in GENOTYPE_SHARD_FIELD_CLASSIFICATION {
            writeln!(classification, "{field}\t{class}").expect("writing to String cannot fail");
        }
        write_new(
            &output.join("genotype-shard-field-classification.tsv"),
            classification.as_bytes(),
        );
        let attestation = format!(
            concat!(
                "schema\tamr.v3-comparison-identity-export.v1\n",
                "source_identity_sha256\t{}\n",
                "compiled_program_root_sha256\t{}\n",
                "initialized_state_root_sha256\t{}\n",
                "full_output_observation_sha256\t{}\n",
                "binding_root_sha256\t{}\n",
                "population\t{}\n",
                "initialization_seed\t{}\n",
                "chunk_count\t{}\n",
                "current_state_output_cells\t{}\n",
                "process_contract_bits\t{}\n",
                "classified_genotype_shard_fields\t{}\n",
                "state_observation_boundary\t{}\n",
                "state_scheduler_boundary\t{}\n",
                "initializer\t{}\n",
                "full_output_columns\t{}\n",
                "full_output_header_sha256\t{}\n",
                "full_output_mapping_sha256\t{}\n",
                "full_output_observation_boundary\t{}\n",
                "full_output_source_families\t{}\n"
            ),
            self.source_identity_sha256_hex(),
            self.compiled_program_root_sha256_hex(),
            self.initialized_state_root_sha256_hex(),
            self.full_output_observation_sha256_hex(),
            self.binding_root_sha256_hex(),
            self.population,
            self.initialization_seed,
            self.chunk_count,
            self.current_state_output_cells,
            self.process_contract_bits,
            GENOTYPE_SHARD_FIELD_CLASSIFICATION.len(),
            V3_INITIALIZED_STATE_OBSERVATION_BOUNDARY,
            V3_INITIALIZED_STATE_SCHEDULER_BOUNDARY,
            V3_INITIALIZED_STATE_INITIALIZER,
            crate::engine_v3::full_output::V1_FULL_COMPAT_COLUMN_COUNT,
            crate::engine_v3::full_output::V1_FULL_COMPAT_HEADER_SHA256,
            V1_V3_FULL_FIELD_MAPPING_SHA256,
            V3_FULL_OUTPUT_OBSERVATION_BOUNDARY,
            FULL_OUTPUT_SOURCE_FAMILIES.len(),
        );
        write_new(&output.join("attestation.tsv"), attestation.as_bytes());
    }
}

fn merge_shards(
    population: usize,
    mut shards: Vec<InitializedStateShardArtifact>,
) -> (
    Vec<(usize, usize, [u8; 32])>,
    Vec<u8>,
    Vec<u64>,
    u64,
    Vec<u64>,
) {
    shards.sort_by_key(|shard| shard.global_start);
    let mut cursor = 0usize;
    let mut current_state_output_row = Vec::<u64>::new();
    let mut logical_state_flags = 0u64;
    let mut logical_state_counts = Vec::<u64>::new();
    let mut parts = BTreeMap::<usize, Vec<InitializedStateChunkPart>>::new();
    for shard in shards {
        assert_eq!(
            shard.global_start, cursor,
            "initialized-state shard gap or overlap"
        );
        cursor = cursor
            .checked_add(shard.people)
            .expect("initialized-state shard population overflow");
        if current_state_output_row.is_empty() {
            current_state_output_row.resize(shard.current_state_output_row.len(), 0);
        }
        assert_eq!(
            shard.current_state_output_row.len(),
            current_state_output_row.len(),
            "initialized-state output row width differs by shard"
        );
        for (total, value) in current_state_output_row
            .iter_mut()
            .zip(shard.current_state_output_row)
        {
            *total = total
                .checked_add(value)
                .expect("initialized-state output stock overflow");
        }
        logical_state_flags |= shard.logical_state_flags;
        if logical_state_counts.is_empty() {
            logical_state_counts.resize(shard.logical_state_counts.len(), 0);
        }
        assert_eq!(
            shard.logical_state_counts.len(),
            logical_state_counts.len(),
            "initialized-state logical count width differs by shard"
        );
        for (total, value) in logical_state_counts
            .iter_mut()
            .zip(shard.logical_state_counts)
        {
            *total = total
                .checked_add(value)
                .expect("initialized-state logical count overflow");
        }
        for part in shard.chunks {
            parts.entry(part.chunk).or_default().push(part);
        }
    }
    assert_eq!(cursor, population, "initialized-state population mismatch");

    let expected_chunks = population.div_ceil(INITIALIZED_STATE_CHUNK_PEOPLE);
    assert_eq!(
        parts.len(),
        expected_chunks,
        "initialized-state chunk coverage drift"
    );
    let mut digests = Vec::with_capacity(expected_chunks);
    let mut initialized_person_records =
        Vec::with_capacity(population * INITIALIZED_PERSON_RECORD_BYTES);
    for chunk in 0..expected_chunks {
        let start = chunk * INITIALIZED_STATE_CHUNK_PEOPLE;
        let end = (start + INITIALIZED_STATE_CHUNK_PEOPLE).min(population);
        let people = end - start;
        let mut chunk_parts = parts
            .remove(&chunk)
            .expect("missing initialized-state chunk");
        chunk_parts.sort_by_key(|part| part.first_global_person);
        let (digest, records) = if chunk_parts.len() == 1 {
            let part = chunk_parts.pop().expect("one chunk part");
            assert_eq!(part.first_global_person, start);
            assert_eq!(part.people, people);
            match part.payload {
                InitializedStateChunkPayload::Complete { digest, records } => {
                    assert_eq!(records.len(), people * INITIALIZED_PERSON_RECORD_BYTES);
                    (digest, records)
                }
                InitializedStateChunkPayload::Fragment(bytes) => {
                    let digest = hash_initialized_chunk(start, people, &bytes);
                    (digest, bytes)
                }
            }
        } else {
            let mut bytes = Vec::with_capacity(people * INITIALIZED_PERSON_RECORD_BYTES);
            let mut part_cursor = start;
            for part in chunk_parts {
                assert_eq!(part.first_global_person, part_cursor);
                let InitializedStateChunkPayload::Fragment(fragment) = part.payload else {
                    panic!("split initialized-state chunk contains an opaque complete digest");
                };
                assert_eq!(
                    fragment.len(),
                    part.people * INITIALIZED_PERSON_RECORD_BYTES
                );
                part_cursor += part.people;
                bytes.extend_from_slice(&fragment);
            }
            assert_eq!(part_cursor, end);
            (hash_initialized_chunk(start, people, &bytes), bytes)
        };
        digests.push((start, people, digest));
        initialized_person_records.extend_from_slice(&records);
    }
    assert_eq!(
        initialized_person_records.len(),
        population * INITIALIZED_PERSON_RECORD_BYTES
    );
    (
        digests,
        initialized_person_records,
        current_state_output_row,
        logical_state_flags,
        logical_state_counts,
    )
}

fn hash_initialized_chunk(start: usize, people: usize, records: &[u8]) -> [u8; 32] {
    assert_eq!(records.len(), people * INITIALIZED_PERSON_RECORD_BYTES);
    let mut bytes = Vec::with_capacity(records.len() + 96);
    append_bytes(&mut bytes, INITIALIZED_CHUNK_SCHEMA);
    append_bytes(&mut bytes, INITIALIZED_PERSON_RECORD_SCHEMA);
    bytes.extend_from_slice(
        &u64::try_from(start)
            .expect("initialized chunk start exceeds u64")
            .to_be_bytes(),
    );
    bytes.extend_from_slice(
        &u64::try_from(people)
            .expect("initialized chunk population exceeds u64")
            .to_be_bytes(),
    );
    bytes.extend_from_slice(
        &u64::try_from(INITIALIZED_PERSON_RECORD_BYTES)
            .expect("initialized record width exceeds u64")
            .to_be_bytes(),
    );
    bytes.extend_from_slice(records);
    sha256(&bytes)
}

fn field_classification_sha256() -> [u8; 32] {
    let mut bytes = Vec::new();
    for &(field, class) in GENOTYPE_SHARD_FIELD_CLASSIFICATION {
        append_bytes(&mut bytes, field.as_bytes());
        append_bytes(&mut bytes, class.as_bytes());
    }
    sha256(&bytes)
}

fn full_output_observation_manifest() -> Vec<u8> {
    use crate::engine_v3::full_output::{
        V1_FULL_COMPAT_BACTERIA_COUNT, V1_FULL_COMPAT_COLUMN_COUNT, V1_FULL_COMPAT_DRUG_COUNT,
        V1_FULL_COMPAT_HEADER_SHA256, V1_FULL_COMPAT_MECHANISM_COUNT,
        V1_FULL_COMPAT_SCHEMA_VERSION,
    };

    let mut bytes = Vec::new();
    append_bytes(
        &mut bytes,
        V3_FULL_OUTPUT_OBSERVATION_SCHEMA_VERSION.as_bytes(),
    );
    bytes.extend_from_slice(&V1_FULL_COMPAT_SCHEMA_VERSION.to_be_bytes());
    bytes.extend_from_slice(&(V1_FULL_COMPAT_COLUMN_COUNT as u64).to_be_bytes());
    bytes.extend_from_slice(&(V1_FULL_COMPAT_BACTERIA_COUNT as u64).to_be_bytes());
    bytes.extend_from_slice(&(V1_FULL_COMPAT_DRUG_COUNT as u64).to_be_bytes());
    bytes.extend_from_slice(&(V1_FULL_COMPAT_MECHANISM_COUNT as u64).to_be_bytes());
    bytes.extend_from_slice(&V1_FULL_CANDIDATE_PRESENT_COLUMNS.to_be_bytes());
    bytes.extend_from_slice(&V1_FULL_DERIVED_PRESENT_COLUMNS.to_be_bytes());
    bytes.extend_from_slice(&V1_FULL_CONTRACT_ZERO_COLUMNS.to_be_bytes());
    append_bytes(&mut bytes, V1_FULL_COMPAT_HEADER_SHA256.as_bytes());
    append_bytes(&mut bytes, V1_V3_FULL_FIELD_MAPPING_SHA256.as_bytes());
    append_bytes(&mut bytes, V3_FULL_OUTPUT_OBSERVATION_BOUNDARY.as_bytes());
    bytes.extend_from_slice(&(FULL_OUTPUT_SOURCE_FAMILIES.len() as u64).to_be_bytes());
    for source in FULL_OUTPUT_SOURCE_FAMILIES {
        append_bytes(&mut bytes, source.as_bytes());
    }
    bytes
}

const FULL_OUTPUT_SOURCE_FAMILIES: [&str; 7] = [
    "daily",
    "activity",
    "testing",
    "infection_context",
    "current_state",
    "resistance",
    "genotype_detail",
];

fn append_census(bytes: &mut Vec<u8>, census: &CurrentDemographyInitializationCensus) {
    for value in [
        census.alive,
        census.unborn,
        census.male,
        census.female,
        census.perceived_penicillin_allergy,
        census.hospital_designated_total,
        census.hospital_designated_alive,
        census.hospital_designated_unborn,
        census.immunodeficiency_none,
        census.immunodeficiency_temporary,
        census.immunodeficiency_chronic,
        census.immunodeficiency_alive_temporary,
        census.immunodeficiency_alive_chronic,
        census.infection_nonzero_slots,
        census.carriage_nonzero_slots,
        census.treatment_nonzero_slots,
        census.infection_resistance_nonzero_slots,
        census.carriage_resistance_nonzero_slots,
        census.infection_logical_slots_covered,
        census.carriage_logical_slots_covered,
        census.treatment_logical_slots_covered,
        census.infection_resistance_logical_slots_covered,
        census.carriage_resistance_logical_slots_covered,
    ] {
        bytes.extend_from_slice(&value.to_be_bytes());
    }
    for values in [
        census.region_age_counts.as_slice(),
        census.immunodeficiency_age_state_counts.as_slice(),
    ] {
        bytes.extend_from_slice(&(values.len() as u64).to_be_bytes());
        for value in values {
            bytes.extend_from_slice(&value.to_be_bytes());
        }
    }
}

fn append_bytes(destination: &mut Vec<u8>, value: &[u8]) {
    destination.extend_from_slice(&(value.len() as u64).to_be_bytes());
    destination.extend_from_slice(value);
}

fn sha256(bytes: &[u8]) -> [u8; 32] {
    Sha256::digest(bytes).into()
}

fn hex_sha256(bytes: &[u8; 32]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut encoded = [0u8; 64];
    for (idx, value) in bytes.iter().copied().enumerate() {
        encoded[idx * 2] = HEX[(value >> 4) as usize];
        encoded[idx * 2 + 1] = HEX[(value & 0x0f) as usize];
    }
    String::from_utf8(encoded.to_vec()).expect("hex is UTF-8")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chunk_merge_is_partition_independent() {
        fn shard(start: usize, end: usize, total: usize) -> InitializedStateShardArtifact {
            let mut builder = InitializedStateShardBuilder::new(start, end - start, total);
            for person in start..end {
                let mut record = [0u8; INITIALIZED_PERSON_RECORD_BYTES];
                record[..8].copy_from_slice(&(person as u64).to_be_bytes());
                builder.push(person, &record);
            }
            let global_person_sum = (start..end).map(|person| person as u64).sum();
            builder.finish(
                vec![end as u64 - start as u64, global_person_sum],
                0,
                vec![end as u64 - start as u64],
            )
        }

        let total = INITIALIZED_STATE_CHUNK_PEOPLE * 2 + 31;
        let one = merge_shards(total, vec![shard(0, total, total)]);
        let split = merge_shards(
            total,
            vec![
                shard(0, 31, total),
                shard(31, INITIALIZED_STATE_CHUNK_PEOPLE + 7, total),
                shard(INITIALIZED_STATE_CHUNK_PEOPLE + 7, total, total),
            ],
        );
        assert_eq!(one.0, split.0);
        assert_eq!(one.1, split.1);
        assert_eq!(one.2, split.2);
        assert_eq!(one.3, split.3);
    }

    #[test]
    fn output_contract_counts_cover_exact_full_width() {
        assert_eq!(
            V1_FULL_CANDIDATE_PRESENT_COLUMNS
                + V1_FULL_DERIVED_PRESENT_COLUMNS
                + V1_FULL_CONTRACT_ZERO_COLUMNS,
            crate::engine_v3::full_output::V1_FULL_COMPAT_COLUMN_COUNT as u64
        );
        assert_eq!(
            hex_sha256(&sha256(&full_output_observation_manifest())),
            "f2523d311c948ad0a539a672a584f547940aafffef1a082aca916d9157ea6207"
        );
    }
}
