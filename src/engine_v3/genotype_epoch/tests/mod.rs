use super::*;
use crate::config::parameter_store;
use crate::engine_v3::acquisition::{
    AcquisitionNativeTraversalScratchProjection, NativeTraversalVectorProjection,
};
use crate::engine_v3::daily_summary::{DailyActivityField, DailyInfectionContextSummaryRow};
use crate::engine_v3::person_infection::PersonInfectionRef;
use crate::simulation::population::{
    mechanism_is_hgt_transferable, Region, ResistanceMechanism, BACTERIA_LIST, DRUG_SHORT_NAMES,
};

mod activity;
mod admissions_and_outputs;
mod carriage_and_prevention;
mod clinical_care;
mod compiled_parameters;
mod context_and_deaths;
mod current_stocks;
mod day_zero;
mod episode_course;
mod episodes;
mod hgt;
mod initialization;
mod parameter_effects;
mod persistence;
mod routes;
mod state_repair;
mod summary_exchange;
mod syndromes_and_care;
mod time_boundaries;
mod treatment_courses;

// Current compiler on the fixed EQ-01 inputs, including the reviewed
// flucloxacillin correction, Stage 3B rules and disabled Stage 3C inputs.
const REFERENCE_COMPILED_ROOT: &str =
    "40715c2455612613998de43ad6c4691ea65e10cbf5ccbdf97d9707376330e233";

pub(super) fn external_fixture() -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    (shard, program)
}

fn route_test_shard(people: usize) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    route_test_shard_with_infection_context(people, true, true)
}

fn route_test_config(people: usize) -> GenotypeEpochRuntimeConfig {
    GenotypeEpochRuntimeConfig {
        people,
        worker_count: 1,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: false,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    }
}

fn route_test_shard_with_infection_context(
    people: usize,
    track_infection_context: bool,
    persist_infection_context: bool,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let program = Arc::new(V3ScientificProgram::from_default_store());
    route_test_shard_with_program_and_config(
        program,
        route_test_config(people),
        track_infection_context,
        persist_infection_context,
    )
}

fn route_test_shard_with_program_and_config(
    program: Arc<V3ScientificProgram>,
    config: GenotypeEpochRuntimeConfig,
    track_infection_context: bool,
    persist_infection_context: bool,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let programs = CompiledScientificPrograms::from_program(program, config.people, 0.5, 64);
    route_test_shard_with_compiled_programs(
        programs,
        config,
        track_infection_context,
        persist_infection_context,
        crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
    )
}

/// Source-bound route-test shard. The complete compiled scientific stack
/// and profile exchange derive from the same supplied matched-baseline
/// store; no subsystem can silently return to the ambient artifact.
fn route_test_shard_with_store_and_config(
    store: &crate::config::ParameterStore,
    config: GenotypeEpochRuntimeConfig,
    track_infection_context: bool,
    persist_infection_context: bool,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let programs = CompiledScientificPrograms::from_store(store, config.people, 0.5, 64);
    let local_persistence = programs.acquisition.local_persistence_params();
    route_test_shard_with_compiled_programs(
        programs,
        config,
        track_infection_context,
        persist_infection_context,
        local_persistence,
    )
}

fn route_test_shard_with_compiled_programs(
    programs: CompiledScientificPrograms,
    config: GenotypeEpochRuntimeConfig,
    track_infection_context: bool,
    persist_infection_context: bool,
    local_persistence: crate::engine_v3::profile_reservoir::LocalPersistenceParams,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let people = config.people;
    let worker_count = config.worker_count;
    assert_eq!(worker_count, 1, "route-test helper is single-worker");
    let program = Arc::clone(&programs.program);
    let bacteria_count = program.bacteria_count();
    let drug_count = program.drug_count();
    let program_ref = &program;
    let applicable_mechanism_mask_by_pair = (0..bacteria_count)
        .flat_map(|bacteria| {
            (0..drug_count).map(move |drug| {
                (0..program_ref.mechanism_count()).fold(0u64, |mask, mechanism| {
                    mask | (u64::from(program_ref.mechanism_applies(mechanism, bacteria, drug))
                        << mechanism)
                })
            })
        })
        .collect::<Vec<_>>();
    let profile_exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
        worker_count,
        programs
            .acquisition
            .hospital_resistance_prune_susceptible_percent()
            .to_vec(),
        applicable_mechanism_mask_by_pair,
        local_persistence,
    ));
    let summary_exchange = Arc::new(SummaryExchange::new(
        worker_count,
        bacteria_count,
        drug_count,
        program.mechanism_count(),
        false,
        true,
        true,
        true,
        true,
        true,
    ));
    let daily_summary_exchange = Arc::new(DailySummaryExchange::new(
        worker_count,
        DailySummaryLayout::new(bacteria_count),
        true,
        true,
        true,
        track_infection_context,
        persist_infection_context,
        false,
        drug_count,
        false,
        false,
    ));
    let shard = GenotypeShard::new(
        0,
        0,
        people,
        CpuAffinity::unpinned(),
        &config,
        Arc::clone(&programs.program),
        Arc::clone(&programs.acquisition),
        Arc::clone(&programs.acquisition_envelopes),
        profile_exchange,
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
        Arc::new(RegionalResistanceExchange::new(
            worker_count,
            programs.program.bacteria_count(),
            programs.program.drug_count(),
        )),
        #[cfg(feature = "v3-b17-mode-observer")]
        Arc::new(B17ModeObserverExchange::new()),
        Arc::new(EpochBarrier::new(worker_count)),
        Arc::new(PipelinedEpochExchange::new(worker_count)),
        None,
    );
    summary_exchange.prepare_log(1);
    daily_summary_exchange.prepare_log(1);
    (shard, program)
}

#[cfg(feature = "v3-b17-mode-observer")]
fn enable_route_test_b17_observer(
    shard: &mut GenotypeShard,
    passes: usize,
) -> Arc<B17ModeObserverExchange> {
    let exchange = Arc::new(B17ModeObserverExchange::new());
    exchange.enable();
    exchange.prepare(passes);
    shard.b17_mode_observer = B17ModeWorkerObserver::new(
        shard.people,
        shard.program.bacteria_count(),
        shard.program.drug_count(),
        Arc::clone(&exchange),
    );
    exchange
}

fn route_test_program_with_initial_level(
    bacteria: usize,
    initial_level: f64,
) -> Arc<V3ScientificProgram> {
    let mut map = crate::config::PARAMETERS.clone();
    map.insert(
        format!("{}_initial_infection_level", BACTERIA_LIST[bacteria]),
        initial_level,
    );
    let store = crate::config::parameter_store_from_map_for_test(&map);
    Arc::new(V3ScientificProgram::from_parameter_store(&store))
}

fn reset_route_test_state(
    shard: &mut GenotypeShard,
    people: usize,
    bacteria_count: usize,
    mechanism_count: usize,
) {
    for infection in shard.infections.iter_mut() {
        *infection = InfectionSlab::default();
    }
    // Reset the slabs and every genotype, tracking, diagnostic, schedule,
    // presence and projection field. Rebuild genotype tables and the
    // mechanism tracker with their production constructors so no stale
    // reference, count or summary survives into a test.
    shard.infection_genotypes =
        ResistanceGenotypeTable::new(&shard.program, ResistanceCompartment::Infection);
    shard
        .infection_genotypes
        .set_infection_context_tracking(shard.summary_exchange.collect_contextual_resistance);
    // Use the same required S67 wiring as production.
    shard
        .infection_genotypes
        .set_hospitalized_sum_tracking(shard.summary_exchange.persist_resistance_summary);
    shard
        .infection_genotypes
        .set_genotype_detail_collection(shard.summary_exchange.collect_genotype_detail);
    shard.microbiome_genotypes = CanonicalMicrobiomeGenotypeTable::new(&shard.program);
    shard.infection_mechanism_tracker = InfectionMechanismTracker::new(
        shard.summary_exchange.collect_genotype_detail,
        bacteria_count,
        mechanism_count,
    );
    shard.diagnostics = DiagnosticStore::default();
    shard.ast_followup = late_ast::Followup::default();
    shard.post_infection_evaluations =
        PostInfectionEvaluationStore::new(people, shard.treatment_program.drug_evaluation_days());
    for bacteria in 0..bacteria_count {
        for person in 0..people {
            shard
                .acquisition_population
                .set_infected(bacteria, person, false);
            shard
                .acquisition_population
                .set_microbiome(bacteria, person, false);
        }
    }
    shard.person_infections = PersonInfectionIndex::new(people);
    shard.pending_lingering_sepsis_clears.clear();
    shard.sepsis_fading_crossings.clear();
    shard.sepsis_testing_observations.clear();
    shard.active_infections_by_person = vec![0; people];
    shard.active_above_eps_infections_by_person = vec![0; people];
    shard.active_clinical_infections_by_person = vec![0; people];
    shard.current_state = CurrentStatePersonTracker::new(people);
    shard.syndrome_primary_transition_scratch.clear();
    shard.clinically_infected_people = 0;
    shard.symptomatic_infections_by_person = vec![0; people];
    shard.symptomatic_people = 0;
    shard.symptomatic_records_by_bacteria = vec![0; bacteria_count];
    shard.sepsis_infections_by_person = vec![0; people];
    shard.sepsis_people = 0;
    shard.recent_sepsis_recoveries.clear();
    shard.sepsis_records_by_bacteria = vec![0; bacteria_count];
    shard.severe_symptomatic_infections_by_person = vec![0; people];
    shard.serious_resistance_infections_by_person = vec![0; people];
    shard.identified_infections_by_person = vec![0; people];
    shard.treatments = TreatmentExposureStore::new(people);
    shard.treatments.rebuild_activity_snapshot();
    shard.microbiomes = DenseMicrobiomeStore::new(people, bacteria_count, mechanism_count);
    shard.treatment_failure_history = TreatmentFailureHistory::new(people);
    shard.hgt_donor_index = None;
}

fn push_route_test_infection(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    mask: u64,
    eligible_day: u32,
) -> usize {
    push_route_test_infection_with_syndrome(shard, program, person, bacteria, mask, 0, eligible_day)
}

fn push_route_test_infection_with_syndrome(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    mask: u64,
    syndrome: u8,
    eligible_day: u32,
) -> usize {
    push_route_test_infection_with_context(
        shard,
        program,
        person,
        bacteria,
        mask,
        syndrome,
        false,
        eligible_day,
    )
}

fn push_route_test_infection_with_context(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    mask: u64,
    syndrome: u8,
    hospital_acquired: bool,
    eligible_day: u32,
) -> usize {
    let profile = shard
        .infection_genotypes
        .activate_mask(program, bacteria, mask);
    let record = shard.infections[bacteria].push(
        person as u32,
        0x5EED,
        mask,
        mask,
        profile,
        syndrome,
        1.0,
        0.0,
        1.0,
        eligible_day,
        -30.0,
        0,
        hospital_acquired,
        mask != 0,
        false,
    );
    shard.infection_mechanism_tracker.activate(bacteria, mask);
    let link = shard.person_infections.insert(person, bacteria, record);
    shard.infections[bacteria].person_link[record] = link;
    shard.active_infections_by_person[person] += 1;
    shard.active_above_eps_infections_by_person[person] += 1;
    if program.included_in_clinical_population_summary(bacteria) {
        increment_person_count(
            &mut shard.active_clinical_infections_by_person[person],
            &mut shard.clinically_infected_people,
        );
    }
    // At level 1.0 the new record crosses epsilon. Update the tracker as
    // the production hook would. Untracked fixtures skip the exchange
    // write. Tracked fixtures use `seed_infection_context_stocks`.
    let stored_positive = shard
        .infection_genotypes
        .profile_has_any_stored_positive(bacteria, profile);
    shard.current_state_infection_activated(
        person,
        bacteria,
        usize::from(syndrome),
        stored_positive,
    );
    record
}

fn mark_route_test_infection_septic(
    shard: &mut GenotypeShard,
    person: usize,
    bacteria: usize,
    record: usize,
) {
    assert_eq!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CLINICAL_SEPSIS,
        0,
        "route fixture must mark sepsis exactly once"
    );
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SEPSIS;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[person],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
}

fn set_route_test_output_regions(
    shard: &mut GenotypeShard,
    living_regions: &[u8],
    current_regions: &[u8],
) {
    assert_eq!(living_regions.len(), shard.alive_by_person.len());
    assert_eq!(current_regions.len(), shard.alive_by_person.len());
    shard
        .region_living_by_person
        .copy_from_slice(living_regions);
    let hospitalized = (0..shard.alive_by_person.len())
        .map(|person| shard.care_population.is_hospitalized(person))
        .collect::<Vec<_>>();
    shard.travel_population = TravelPopulation::new(
        shard.global_start,
        living_regions.to_vec(),
        current_regions.to_vec(),
        vec![0; living_regions.len()],
        &shard.alive_by_person,
        &hospitalized,
    );
}

fn insert_route_test_microbiome(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    mask: u64,
) {
    let profile = shard
        .microbiome_genotypes
        .activate_mask(program, bacteria, mask);
    // Unknown acquisition date: the named missing sentinel preserves the
    // legacy base-hazard semantics these route tests were built on.
    shard.microbiomes.insert(
        person,
        bacteria,
        mask,
        profile,
        MISSING_MICROBIOME_ACQUISITION_DAY,
        MICROBIOME_EVENT_UNSCHEDULED,
    );
}

fn route_test_bacteria_idx(name: &str) -> usize {
    BACTERIA_LIST
        .iter()
        .position(|&bacteria| bacteria == name)
        .expect(name)
}

fn route_test_mechanism_idx(mechanism: ResistanceMechanism) -> usize {
    ResistanceMechanism::all()
        .iter()
        .position(|&candidate| candidate == mechanism)
        .expect("mechanism should exist")
}

// Helpers for comparing post-rule S18 and S24 stocks

/// Commit the owner's current post-rule stocks and return the drained
/// infection-context log for this route-test stage.
fn commit_route_test_day(shard: &mut GenotypeShard, epoch: u64) -> DailyInfectionContextSummaryLog {
    shard.daily_summary.begin_day(true);
    shard.daily_summary_exchange.publish(
        0,
        epoch,
        &shard.daily_summary,
        [
            &shard.activity_sum_by_bacteria,
            &shard.max_activity_sum_by_bacteria,
            &shard.pure_activity_sum_by_bacteria,
            &shard.max_pure_activity_sum_by_bacteria,
            &shard.potential_activity_sum_by_bacteria,
            &shard.max_potential_activity_sum_by_bacteria,
        ],
    );
    shard.daily_summary_exchange.reduce(0);
    shard.daily_summary_exchange.commit(epoch);
    shard.daily_summary_exchange.take_infection_context_log()
}

fn bl08ab_drug_bit(drug: usize) -> u64 {
    1u64 << drug
}

/// Normalizes every person to the community so care-location assertions
/// are independent of SyntheticStress's randomized initial hospitalization.
/// Infection slabs are still empty when this runs, so the paired stock
/// update is a no-op.
fn reset_route_test_care(shard: &mut GenotypeShard, people: usize) {
    for person in 0..people {
        if shard
            .care_population
            .discharge(person, shard.age_days_at_anchor_by_person[person])
        {
            shard.set_person_infection_hospitalized(person, false);
        }
    }
}

fn configure_sepsis_recovery_region_fixture(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    home_region: Region,
    current_region: Region,
) {
    reset_route_test_state(
        shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(shard, 1);
    shard.region_living_by_person[0] = home_region as u8;
    let age_days = shard.age_days_at_anchor_by_person[0];
    let disruption = shard.acquisition_population.disruption(0);
    shard.acquisition_population.update_context_and_disruption(
        0,
        AcquisitionPersonContext::from_person_values(
            current_region as u8,
            home_region as u8,
            age_days,
            false,
        ),
        disruption,
        &shard.acquisition_envelopes,
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = push_route_test_infection(shard, program, 0, bacteria, 0, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SEPSIS;
    shard.infections[bacteria].sepsis_duration_days[record] =
        shard.clinical_program.sepsis_minimum_duration_days().max(0) as u16;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[0],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
}

/// Compares one published context row against the independent final-slab
/// oracle (strict `level > INFECTION_EPS`, current microbiome presence,
/// current care location, current profile resistance positivity).
fn assert_published_context_matches_oracle(
    shard: &GenotypeShard,
    row: DailyInfectionContextSummaryRow<'_>,
) {
    let (
        active,
        carrier,
        hospitalized,
        resistant,
        resistant_carrier,
        resistant_hospitalized,
        oracle_hospital_acquired_sum_q,
        _,
    ) = shard.debug_infection_context_stocks();
    // The exact integer hospital-acquired numerator plane is asserted,
    // never discarded: the maintained stock must equal the independent
    // fresh per-record scan in integer numerator space.
    assert_eq!(
        shard
            .infection_genotypes
            .collect_summary()
            .hospital_acquired_sum_q_by_pair,
        oracle_hospital_acquired_sum_q,
        "hospital-acquired numerator plane diverged from the independent fresh scan"
    );
    for bacteria in 0..active.len() {
        assert_eq!(
            row.count(DailyInfectionContextField::CarrierInfections, bacteria),
            carrier[bacteria],
            "carrier plane diverged from the independent oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
            active[bacteria] - carrier[bacteria],
            "non-carrier plane diverged from the independent oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::CurrentlyHospitalizedInfections,
                bacteria
            ),
            hospitalized[bacteria],
            "currently-hospitalized plane diverged from the oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::CurrentlyCommunityInfections,
                bacteria
            ),
            active[bacteria] - hospitalized[bacteria],
            "currently-community plane diverged from the oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::ResistantCarrierInfections,
                bacteria
            ),
            resistant_carrier[bacteria],
            "resistant-carrier plane diverged from the oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::ResistantNonCarrierInfections,
                bacteria
            ),
            resistant[bacteria] - resistant_carrier[bacteria],
            "resistant-non-carrier plane diverged from the oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
                bacteria
            ),
            resistant_hospitalized[bacteria],
            "resistant-hospitalized plane diverged from the oracle for bacterium {bacteria}"
        );
        assert_eq!(
            row.count(
                DailyInfectionContextField::ResistantCurrentlyCommunityInfections,
                bacteria
            ),
            resistant[bacteria] - resistant_hospitalized[bacteria],
            "resistant-community plane diverged from the oracle for bacterium {bacteria}"
        );
    }
}

/// Finds a host-eligible mechanism bit whose activated infection profile
/// has at least one positive drug lane.
fn route_test_infection_resistant_mask(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    bacteria: usize,
) -> u64 {
    let host_mask = program.host_eligible_mechanism_mask(bacteria);
    (0..program.mechanism_count())
        .filter(|&mechanism| host_mask & (1u64 << mechanism) != 0)
        .find(|&mechanism| {
            let profile =
                shard
                    .infection_genotypes
                    .activate_mask(program, bacteria, 1u64 << mechanism);
            let has_positive_lane = shard
                .infection_genotypes
                .profile_has_any_positive(bacteria, profile);
            shard.infection_genotypes.deactivate(bacteria, profile);
            has_positive_lane
        })
        .map(|mechanism| 1u64 << mechanism)
        .expect("fixture needs an infection-resistance-capable mechanism")
}

// A panic during a transaction poisons the runtime. Later `run` calls
// must refuse to start so generations cannot overlap or mix. Successful
// calls must leave the runtime reusable.
//
// With one worker a dispatch panic leaves no other worker in flight.
// The separate child-process tests `multi_worker_failure_child_oracle`
// and `constructor_startup_failure_fails_closed_and_joins_partials`
// check that surviving workers abort coordination waits and teardown
// completes in bounded time.
#[test]
fn poisoned_runtime_fails_closed_on_later_run() {
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 256,
        worker_count: 1,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 2,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    };
    let run_config = || GenotypeEpochRunConfig {
        passes: 1,
        epoch_start: 100,
        seed: 0xA4A4_0000_0000_0001,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 128,
    };
    let mut runtime = GenotypeEpochRuntime::new(build_config());
    // Success-path witness: two complete runs leave the runtime freely
    // reusable; the poison gate stays closed.
    runtime.run(run_config());
    runtime.run(run_config());
    // Kill the only worker: its command receiver drops with its thread,
    // so the next dispatch fails on the very first send with nothing in
    // flight.
    runtime.workers[0]
        .tx
        .send(WorkerCommand::Stop)
        .expect("stop command should send");
    runtime.workers[0]
        .join
        .take()
        .expect("worker join handle")
        .join()
        .expect("stopped worker exits cleanly");
    // The next run panics mid-transaction (its first dispatch hits the
    // disconnected channel).
    let first = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(run_config());
    }));
    assert!(first.is_err(), "dispatch to a dead worker must panic");
    // The poisoned runtime now fails closed immediately: no dispatch, no
    // overlap, no silent hang.
    let second = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(run_config());
    }));
    let panic = second.expect_err("a poisoned runtime must refuse to run");
    let message = panic
        .downcast_ref::<String>()
        .map(String::as_str)
        .or_else(|| panic.downcast_ref::<&'static str>().copied())
        .unwrap_or("");
    assert!(
        message.contains("poisoned"),
        "the poison panic must name the poisoned state, got: {message}"
    );
    // Drop is tidy: the only worker thread already exited and its join
    // handle was consumed above.
    drop(runtime);
}

// Run the failure case in a child copy of this test executable. The
// parent enforces a wall-clock deadline and kills and reaps a timed-out
// child so a stalled worker cannot outlive the test. Child-mode tests
// return immediately when invoked by an ordinary suite.
fn multi_worker_test_config() -> GenotypeEpochRuntimeConfig {
    GenotypeEpochRuntimeConfig {
        people: 65_536,
        worker_count: 2,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 2,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    }
}

fn multi_worker_run_config(epoch_start: u64) -> GenotypeEpochRunConfig {
    GenotypeEpochRunConfig {
        passes: 3,
        epoch_start,
        seed: 0xB1B1_0000_0000_0001,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 128,
    }
}

fn run_child_mode(mode_env: &str, child_test: &str, deadline_secs: u64) -> String {
    use std::io::Read as _;
    let exe = std::env::current_exe().expect("current test executable");
    let mut child = std::process::Command::new(exe)
        .args(["--exact", child_test, "--nocapture", "--test-threads=1"])
        .env(mode_env, "1")
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::null())
        .spawn()
        .expect("child test executable launches");
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(deadline_secs);
    let status = loop {
        if let Some(status) = child.try_wait().expect("child waitable") {
            break status;
        }
        if std::time::Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            panic!("{child_test} exceeded its wall deadline and was killed and reaped");
        }
        std::thread::sleep(std::time::Duration::from_millis(25));
    };
    let mut stdout = String::new();
    child
        .stdout
        .take()
        .expect("child stdout captured")
        .read_to_string(&mut stdout)
        .expect("child stdout readable");
    assert!(
        status.success(),
        "{child_test} must exit successfully, got {status:?}; stdout: {stdout}"
    );
    stdout
}

fn panic_message(panic: &(dyn std::any::Any + Send)) -> String {
    panic
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| panic.downcast_ref::<&'static str>().map(|s| s.to_string()))
        .unwrap_or_default()
}

#[test]
fn startup_failure_child_mode() {
    if std::env::var("AMR_V3_STARTUP_FAILURE_CHILD").is_err() {
        return;
    }
    // The seam fires worker 1's panic after its construction merge but
    // before its ready send. Every worker relinquishes its ready sender
    // after its single startup outcome, so the channel disconnects and
    // the constructor fails closed instead of waiting forever.
    STARTUP_PANIC_WORKER_FOR_TEST.store(1, Ordering::Relaxed);
    let outcome = std::panic::catch_unwind(|| {
        let _runtime = GenotypeEpochRuntime::new(multi_worker_test_config());
    });
    let panic =
        outcome.expect_err("construction must fail closed when a worker exits before readiness");
    let message = panic_message(&*panic);
    assert!(
        message.contains("2 partially constructed workers stopped and joined"),
        "the constructor must stop and join EXACTLY the two spawned workers (the panicked one and its healthy peer), got: {message}"
    );
    println!("CHILD_STARTUP: failed_closed_and_joined");
}

#[test]
fn constructor_startup_failure_fails_closed_and_joins_partials() {
    let stdout = run_child_mode(
        "AMR_V3_STARTUP_FAILURE_CHILD",
        "engine_v3::genotype_epoch::tests::startup_failure_child_mode",
        120,
    );
    assert!(stdout.contains("CHILD_STARTUP: failed_closed_and_joined"));
}

// Fail the second spawn so exactly one worker exists when construction
// fails. An exact join count catches both a leak and an extra spawn.
#[test]
fn spawn_failure_child_mode() {
    if std::env::var("AMR_V3_SPAWN_FAILURE_CHILD").is_err() {
        return;
    }
    SPAWN_FAIL_AT_WORKER_FOR_TEST.store(1, Ordering::Relaxed);
    let outcome = std::panic::catch_unwind(|| {
        let _runtime = GenotypeEpochRuntime::new(multi_worker_test_config());
    });
    let panic = outcome.expect_err("construction must fail closed when a worker cannot spawn");
    let message = panic_message(&*panic);
    assert!(
        message.contains("should spawn"),
        "the constructor must report the original spawn error, got: {message}"
    );
    assert!(
        message.contains("1 partially constructed workers stopped and joined"),
        "the constructor must stop and join EXACTLY the one already-spawned worker, got: {message}"
    );
    println!("CHILD_SPAWN: failed_closed_joined_1");
}

#[test]
fn constructor_spawn_failure_fails_closed_and_joins_partials() {
    let stdout = run_child_mode(
        "AMR_V3_SPAWN_FAILURE_CHILD",
        "engine_v3::genotype_epoch::tests::spawn_failure_child_mode",
        120,
    );
    assert!(stdout.contains("CHILD_SPAWN: failed_closed_joined_1"));
}

#[test]
fn post_dispatch_panic_child_mode() {
    if std::env::var("AMR_V3_POST_DISPATCH_PANIC_CHILD").is_err() {
        return;
    }
    POST_DISPATCH_PANIC_WORKER_FOR_TEST.store(1, Ordering::Relaxed);
    POST_DISPATCH_PANIC_RUN_ORDINAL.store(2, Ordering::Relaxed);
    let mut runtime = GenotypeEpochRuntime::new(multi_worker_test_config());
    // Success witness: a healthy 2-worker run completes (ordinal 1,
    // epochs 100..103).
    runtime.run(multi_worker_run_config(100));
    // Second run at epochs 103..106 (time never regresses): every Run
    // command dispatches successfully, then worker 1 panics
    // mid-generation (its second run command) while worker 0 can be
    // waiting at a real production coordination point.
    let first = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(multi_worker_run_config(103));
    }));
    assert!(
        first.is_err(),
        "run() must fail after the post-dispatch worker panic"
    );
    assert!(
        runtime.fault.is_set(),
        "the dying worker's exit guard must signal the shared fault"
    );
    println!("CHILD_POST: run_failed_and_fault_signaled");
    let survivor = runtime.workers[0]
        .join
        .take()
        .expect("survivor join handle");
    let survivor_panic = survivor
        .join()
        .expect_err("the survivor must abort (panic), not wait forever for the dead generation");
    let survivor_message = panic_message(&*survivor_panic);
    assert!(
        survivor_message.contains("a peer worker failed this generation"),
        "the survivor's abort must be the shared-fault coordination abort, got: {survivor_message}"
    );
    println!("CHILD_POST: survivor_aborted");
    let second = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(multi_worker_run_config(103));
    }));
    let panic = second.expect_err("a poisoned runtime must refuse to run");
    let message = panic_message(&*panic);
    assert!(
        message.contains("poisoned"),
        "immediate reuse must name permanent poison, got: {message}"
    );
    println!("CHILD_POST: poison_named");
    drop(runtime);
    println!("CHILD_POST: teardown_ok");
}

#[test]
fn partial_dispatch_failure_child_mode() {
    if std::env::var("AMR_V3_PARTIAL_DISPATCH_CHILD").is_err() {
        return;
    }
    let mut runtime = GenotypeEpochRuntime::new(multi_worker_test_config());
    runtime.run(multi_worker_run_config(100));
    // Pre-stop worker 1 (retained send-failure leg): its exit guard
    // signals the fault, and the next dispatch (epochs 103..106, so
    // time never regresses) fails at worker 1's send.
    runtime.workers[1]
        .tx
        .send(WorkerCommand::Stop)
        .expect("stop command should send");
    runtime.workers[1]
        .join
        .take()
        .expect("worker join handle")
        .join()
        .expect("stopped worker exits cleanly");
    assert!(runtime.fault.is_set());
    let first = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(multi_worker_run_config(103));
    }));
    assert!(first.is_err(), "dispatch to a dead worker must panic");
    let survivor = runtime.workers[0]
        .join
        .take()
        .expect("survivor join handle");
    let survivor_panic = survivor
        .join()
        .expect_err("the survivor must abort out of its coordination wait");
    let survivor_message = panic_message(&*survivor_panic);
    assert!(
        survivor_message.contains("a peer worker failed this generation"),
        "the survivor's abort must be the shared-fault coordination abort, got: {survivor_message}"
    );
    println!("CHILD_PARTIAL: send_failed_and_survivor_aborted");
    let second = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        runtime.run(multi_worker_run_config(103));
    }));
    let panic = second.expect_err("a poisoned runtime must refuse to run");
    let message = panic_message(&*panic);
    assert!(
        message.contains("poisoned"),
        "immediate reuse must name permanent poison, got: {message}"
    );
    println!("CHILD_PARTIAL: poison_named");
    drop(runtime);
    println!("CHILD_PARTIAL: teardown_ok");
}

#[test]
fn multi_worker_failure_child_oracle() {
    let post = run_child_mode(
        "AMR_V3_POST_DISPATCH_PANIC_CHILD",
        "engine_v3::genotype_epoch::tests::post_dispatch_panic_child_mode",
        180,
    );
    for sentinel in [
        "CHILD_POST: run_failed_and_fault_signaled",
        "CHILD_POST: survivor_aborted",
        "CHILD_POST: poison_named",
        "CHILD_POST: teardown_ok",
    ] {
        assert!(post.contains(sentinel), "missing sentinel {sentinel}");
    }
    let partial = run_child_mode(
        "AMR_V3_PARTIAL_DISPATCH_CHILD",
        "engine_v3::genotype_epoch::tests::partial_dispatch_failure_child_mode",
        180,
    );
    for sentinel in [
        "CHILD_PARTIAL: send_failed_and_survivor_aborted",
        "CHILD_PARTIAL: poison_named",
        "CHILD_PARTIAL: teardown_ok",
    ] {
        assert!(partial.contains(sentinel), "missing sentinel {sentinel}");
    }
}

// ------------------------------------------------------------------
// Local persistence through the production acquisition path
// ------------------------------------------------------------------

const FORCED_PERSISTENCE_PARAMS: crate::engine_v3::profile_reservoir::LocalPersistenceParams =
    crate::engine_v3::profile_reservoir::LocalPersistenceParams {
        enabled: true,
        virtual_profile_mass: f64::MAX,
        max_sampling_probability: 1.0,
    };

// Use this for scenarios that need nonempty paths or a particular draw outcome.
fn reference_route_test_shard(people: usize) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    route_test_shard_with_local_persistence(
        people,
        crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
    )
}

/// A route-test shard whose profile exchange carries the given typed
/// persistence parameters; the archive is planted explicitly through
/// the production direct-collective route.
fn route_test_shard_with_local_persistence(
    people: usize,
    params: crate::engine_v3::profile_reservoir::LocalPersistenceParams,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    // Forced archive cases require a day with both acquisitions and inherited profiles.
    let programs = CompiledScientificPrograms::from_store(
        crate::config::reference_inputs_for_test(),
        people,
        0.5,
        64,
    );
    route_test_shard_with_compiled_programs(programs, route_test_config(people), true, true, params)
}

/// Plant one host-eligible genotype per (region, stratum, bacterium)
/// through the production direct-collective exchange route, so any
/// generated acquisition event finds a nonempty local archive.
fn plant_persistence_archive_grid(shard: &mut GenotypeShard, program: &V3ScientificProgram) {
    let observations: Vec<ProfileObservation> = (0..program.bacteria_count())
        .filter(|&bacteria| program.host_eligible_mechanism_mask(bacteria) != 0)
        .flat_map(|bacteria| {
            let host = program.host_eligible_mechanism_mask(bacteria);
            let mask = host & host.wrapping_neg();
            (0..crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT).flat_map(
                move |region| {
                    [false, true].map(move |hospital| ProfileObservation {
                        region: region as u8,
                        bacteria: bacteria as u8,
                        hospital,
                        mask,
                    })
                },
            )
        })
        .collect();
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xA9C9_5EED_00D1_5EA5,
        retention_key: 0xA9C9_5EED_00D1_5EA5,
    };
    // SAFETY: this test thread is the unique logical owner of worker 0
    // for this fixture exchange phase; the single thread sequences the
    // whole phase, so no concurrent phase exists for the fixture's
    // lifetime.
    unsafe {
        shard
            .profile_exchange
            .synchronize_worker(0, observations, 1.0, 1.0, phase);
    }
}

// ---- current-upstream episode-ownership contract journeys ----------
//
// The corrected upstream law (`UCL/amr` 2e75f430): every positive
// infection record owns its person/bacterium pair and blocks
// reacquisition — including a clinically inactive record at or below
// INFECTION_EPS — until the episode retires at exact zero or through
// immune clearance. A forced or generated event on an owned pair is
// rejected before the prevention gate with no state mutation; a fresh
// (record-absent) slot takes the ordinary fresh transaction.
const LINGERING_LEVEL: f64 = 0.0005;

const STALE_EFFECT_SENTINEL: f64 = 7.5;

struct LingeringJourney {
    person: usize,
    bacteria: usize,
    context: AcquisitionPersonContext,
    fresh_stream: u64,
    record: usize,
    /// The record's actual level after the production down-crossing; the
    /// exact f64 the level step produced, always inside the band.
    band_level: f64,
}

/// Find an untreated non-carrier non-infected person with a positive
/// human-reservoir probability for this bacterium.
fn find_lingering_pair(
    shard: &GenotypeShard,
    bacteria: usize,
) -> (usize, AcquisitionPersonContext) {
    (0..shard.people)
        .filter_map(|person| {
            let context = shard.acquisition_population.context(person);
            if shard.microbiomes.contains(person, bacteria)
                || shard.acquisition_population.is_infected(bacteria, person)
                || !shard
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
            {
                return None;
            }
            (shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, context.in_hospital)
                > 0.0)
                .then_some((person, context))
        })
        .next()
        .expect("an untreated non-carrier non-infected pair must exist")
}

/// Acquire an infection through the production apply path and use
/// `progress_infections` to cross into the lingering band. That crossing
/// updates context stocks, owner links and clinical fields as it would
/// for a decaying infection. Set only the pre-crossing growth rate and
/// a nonzero stored numerator sentinel after the transition.
fn lingering_fixture(
    shard: &mut GenotypeShard,
    _program: &V3ScientificProgram,
    bacteria: usize,
    day: u64,
) -> LingeringJourney {
    shard.acquisition_events = true;
    shard.treatments.rebuild_activity_snapshot();
    let (person, context) = find_lingering_pair(shard, bacteria);
    let human_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, context.in_hospital);
    // The pinned stream avoids a runtime search. The human-gate draw
    // `unit_f64(splitmix64(0x24e0a7a0b865909c ^ 0x452821E638D01377))` is
    // exactly 0.0, so it passes every positive human-reservoir probability.
    // The assertion checks this value. The stored slab stream is
    // splitmix64(stream ^ 0x8EBC6AF09C88C6E3) = 0xcee0d061687eeed3.
    assert!(
        human_probability > 0.0,
        "the pinned fresh stream needs a positive human-reservoir probability, got {human_probability}"
    );
    let fresh_stream = 0x24e0_a7a0_b865_909cu64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        fresh_stream,
    )];
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(day, 0xA17E_5EED);
    assert_eq!(
        report.infection.events, 1,
        "the fresh acquisition must land"
    );
    let record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the fresh record must exist")
        .record as usize;
    let initial_level = shard.infections[bacteria].level[record];
    assert!(
        initial_level > INFECTION_EPS,
        "the fixture starts from an active infection"
    );
    // Freeze every other record on this bacterium (zero growth, zero
    // effect) so the only context-stock movement during the production
    // progression is this pair's down-crossing, and disable the immune
    // route so no draw can retire the record mid-fixture. Both are
    // pre-cross arrangements; the transition itself is production.
    for other in 0..shard.infections[bacteria].len() {
        if other != record {
            shard.infections[bacteria].baseline_change[other] = 0.0;
            shard.infections[bacteria].antibiotic_effect[other] = 0.0;
        }
    }
    shard.infections[bacteria].baseline_change[record] = LINGERING_LEVEL - initial_level;
    shard.infections[bacteria].response_multiplier[record] = 1.0;
    shard.infections[bacteria].antibiotic_effect[record] = 0.0;
    shard.immune_clearance = false;
    shard.progress_infections(day + 1, 0xD1A6_0001);
    let band_level = shard.infections[bacteria].level[record];
    assert!(
        (0.0001..=INFECTION_EPS).contains(&band_level),
        "the production down-crossing must land in the lingering band, got {band_level}"
    );
    // The stale numerator sentinel a decayed infection carries in the
    // band (the production transition does not touch the stored value).
    shard.infections[bacteria].antibiotic_effect[record] = STALE_EFFECT_SENTINEL;
    // The fresh apply marks the treatment context dirty; clear the
    // snapshot flag so the next stage reads legally.
    shard.treatments.rebuild_activity_snapshot();
    LingeringJourney {
        person,
        bacteria,
        context,
        fresh_stream,
        record,
        band_level,
    }
}

/// The slab stream the apply path stores for an event (production
/// `splitmix64(event.stream ^ 0x8EBC_6AF0_9C88_C6E3)` at push).
fn record_stream_of(event_stream: u64) -> u64 {
    splitmix64(event_stream ^ 0x8EBC_6AF0_9C88_C6E3)
}

/// Apply a forced acquisition for the same pair on the next day.
/// Return the report and the pinned stream, which differs from the
/// fresh stream and needs no runtime search. The human-gate draw
/// `unit_f64(splitmix64(0xbd1e67e1d1195aca ^ 0x452821E638D01377))`
/// is exactly 0.0 and passes every positive probability. The stored
/// slab stream is
/// splitmix64(stream ^ 0x8EBC6AF09C88C6E3) = 0x5afd5ed8a1be6d30.
fn apply_second_event(
    shard: &mut GenotypeShard,
    journey: &LingeringJourney,
    day: u64,
) -> (AcquisitionApplyReport, u64) {
    let stream = 0xbd1e_67e1_d119_5acau64;
    assert_ne!(
        stream, journey.fresh_stream,
        "fresh and replacement streams must be deliberately distinct"
    );
    assert!(
        shard
            .acquisition_program
            .infection_human_reservoir_probability(journey.bacteria, journey.context.in_hospital)
            > 0.0,
        "the pinned replacement stream needs a positive human-reservoir probability"
    );
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        journey.person as u32,
        journey.bacteria as u8,
        journey.context,
        stream,
    )];
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    (shard.apply_acquisition_events(day, 0xBEE5_0000), stream)
}

/// Publish one day through the exchange to check committed output
/// independently of the counters for evaluated events.
fn publish_daily_summary(shard: &mut GenotypeShard, epoch: u64) -> DailySummaryLog {
    shard.daily_summary_exchange.publish(
        0,
        epoch,
        &shard.daily_summary,
        [
            &shard.activity_sum_by_bacteria,
            &shard.max_activity_sum_by_bacteria,
            &shard.pure_activity_sum_by_bacteria,
            &shard.max_pure_activity_sum_by_bacteria,
            &shard.potential_activity_sum_by_bacteria,
            &shard.max_potential_activity_sum_by_bacteria,
        ],
    );
    shard.daily_summary_exchange.reduce(0);
    shard.daily_summary_exchange.commit(epoch);
    shard.daily_summary_exchange.take_log()
}

/// Park the journey record at an exact target level INSIDE the
/// maintained band: arrange the level bits directly (a valid band
/// state), zero growth/effect, and run one production progression step.
/// The step's `old + 0 - 0` is bit-exact, so the landing equals the
/// arranged bits and no EPS crossing or stock drift can occur.
/// Asserts the exact target bits before and after the production step.
fn park_at_exact_level(
    shard: &mut GenotypeShard,
    journey: &LingeringJourney,
    target: f64,
    day: u64,
) {
    assert!(
        (0.0001..=INFECTION_EPS).contains(&target),
        "parking is only coherent inside the maintained band"
    );
    let infection = &mut shard.infections[journey.bacteria];
    infection.level[journey.record] = target;
    infection.baseline_change[journey.record] = 0.0;
    infection.antibiotic_effect[journey.record] = 0.0;
    infection.response_multiplier[journey.record] = 1.0;
    shard.progress_infections(day, 0xD1A6_0002);
    assert_eq!(
        shard.infections[journey.bacteria].level[journey.record].to_bits(),
        target.to_bits(),
        "the zero-growth production step must preserve the arranged bits"
    );
}

/// Step the journey record from its current level by exactly one
/// arranged delta whose addition is bit-exact (one-ulp and
/// Sterbenz-exact steps only), through production progression. Asserts
/// the exact resulting bits.
fn step_to_exact_level(
    shard: &mut GenotypeShard,
    journey: &LingeringJourney,
    target: f64,
    day: u64,
) {
    let infection = &mut shard.infections[journey.bacteria];
    infection.antibiotic_effect[journey.record] = 0.0;
    infection.response_multiplier[journey.record] = 1.0;
    infection.baseline_change[journey.record] = target - infection.level[journey.record];
    shard.progress_infections(day, 0xD1A6_0002);
    assert_eq!(
        shard.infections[journey.bacteria].level[journey.record].to_bits(),
        target.to_bits(),
        "the arranged step must land bit-exactly on the target"
    );
}

/// The pair's minimum installed clearance due, decoded from the real
/// clearance wheel through the existing read-only test projections
/// (cfg-specific shape, identical meaning). `None` when no entry is
/// installed, so the `MICROBIOME_EVENT_UNSCHEDULED` sentinel can never
/// satisfy an "installed no earlier than" claim vacuously.
fn pair_clearance_due_for_test(shard: &GenotypeShard, pair: u32, current_day: u64) -> Option<u32> {
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        let _ = current_day;
        shard
            .microbiome_clearance_wheel
            .projected_entries_for_test()
            .into_iter()
            .filter(|&(entry_pair, _)| entry_pair == pair)
            .map(|(_, due)| due)
            .min()
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        shard
            .microbiome_clearance_wheel
            .projected_entries_for_test(current_day)
            .into_iter()
            .filter(|&(entry_pair, _, _)| entry_pair == pair)
            .map(|(_, due, _)| due)
            .min()
    }
}

fn enable_production_donor_index(
    shard: &mut GenotypeShard,
    people: usize,
    program: &V3ScientificProgram,
) {
    let indexed_pairs = shard
        .resistance_program
        .hgt_envelope_paths()
        .iter()
        .map(|path| (path.donor_bacteria as usize, path.mechanism as usize))
        .collect::<Vec<_>>();
    shard.hgt_donor_index = Some(HgtDonorIndex::new(
        people,
        program.bacteria_count(),
        program.mechanism_count(),
        indexed_pairs,
    ));
}

fn pick_activity_fixture(
    program: &V3ScientificProgram,
    exclude_bacteria: Option<usize>,
    exclude_drug: Option<usize>,
) -> Option<(usize, usize, usize, usize)> {
    pick_activity_fixture_with(program, exclude_bacteria, exclude_drug, false)
}

fn pick_activity_fixture_with(
    program: &V3ScientificProgram,
    exclude_bacteria: Option<usize>,
    exclude_drug: Option<usize>,
    require_susceptible: bool,
) -> Option<(usize, usize, usize, usize)> {
    let bacteria_count = program.bacteria_count();
    let drug_count = program.drug_count();
    let potency = program.pair_potency();
    let penetration = program.syndrome_drug_penetration();
    let enhancement = program.mechanism_enhancement_by_drug();
    for bacteria in 0..bacteria_count {
        if Some(bacteria) == exclude_bacteria {
            continue;
        }
        for drug in 0..drug_count {
            if Some(drug) == exclude_drug {
                continue;
            }
            if potency[program.pair_index(bacteria, drug)] <= 0.0 {
                continue;
            }
            for mechanism in 0..program.mechanism_count() {
                if !program.mechanism_applies(mechanism, bacteria, drug) {
                    continue;
                }
                let effect = enhancement[mechanism * drug_count + drug];
                if effect <= 0.0 {
                    continue;
                }
                if require_susceptible && effect >= 1.0 {
                    continue;
                }
                let syndrome = (0..program.syndrome_count())
                    .find(|&syndrome| penetration[syndrome * drug_count + drug] > 0.0)
                    .expect("fixture needs a penetrated syndrome");
                return Some((bacteria, drug, mechanism, syndrome));
            }
        }
    }
    None
}

/// Refresh the donor index from the shard's current scientific state
/// after fixture mutation. Production construction must have created
/// the index so this helper cannot mask a missing authority.
fn reseed_hgt_index(shard: &mut GenotypeShard) {
    let indexed_pairs = shard
        .resistance_program
        .hgt_envelope_paths()
        .iter()
        .map(|path| (path.donor_bacteria as usize, path.mechanism as usize));
    let mut index = HgtDonorIndex::new(
        shard.people,
        shard.program.bacteria_count(),
        shard.program.mechanism_count(),
        indexed_pairs,
    );
    for person in 0..shard.people {
        let mut present = shard.microbiomes.bacteria_mask(person);
        while present != 0 {
            let bacteria = present.trailing_zeros() as usize;
            present &= present - 1;
            index.transition_microbiome(
                person,
                bacteria,
                0,
                shard.microbiomes.mask(person, bacteria),
                false,
            );
        }
        for bacteria in 0..shard.program.bacteria_count() {
            if let Some(reference) = shard.person_infections.find_bacteria(person, bacteria) {
                let record = reference.record as usize;
                let any_mask = shard.infections[bacteria].any_mask[record];
                let microbiome_mask = if shard.microbiomes.contains(person, bacteria) {
                    shard.microbiomes.mask(person, bacteria)
                } else {
                    0
                };
                index.transition_infection(person, bacteria, 0, any_mask, microbiome_mask);
            }
        }
    }
    *shard
        .hgt_donor_index
        .as_mut()
        .expect("The production run must own the HGT donor index") = index;
}

// Current-state stocks for S58, S60, S67, S69 and B13

/// Replace the untracked daily-summary exchange after the state reset.
/// The fresh exchange tracks and persists current stocks, keeping the
/// SyntheticStress construction seed out of the asserted rows. All
/// membership changes pass through production hooks, including those
/// in `push_route_test_infection` and the treatment start/stop wrappers.
/// The tracker and exchange must agree without reseeding.
fn route_test_shard_tracked_current_state(
    people: usize,
) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let exchange = Arc::new(DailySummaryExchange::new(
        1,
        DailySummaryLayout::new(program.bacteria_count()),
        true,
        true,
        true,
        true,
        true,
        false,
        program.drug_count(),
        true,
        true,
    ));
    exchange.prepare_log(64);
    shard.daily_summary_exchange = exchange;
    // Mirror construction-time initialization for the baseline living,
    // regional, age, and care-location stocks before route hooks add any
    // hand-built infection or treatment membership. Without this seed a
    // later production death route would correctly attempt to remove a
    // baseline person from an uninitialized test-only reducer row.
    shard.seed_current_state_stocks();
    (shard, program)
}

/// Start a current drug as in production. A 0->1 transition triggers
/// the reducer hook. Refreshing the same drug leaves the count unchanged.
fn route_test_start_drug(shard: &mut GenotypeShard, person: usize, drug: usize) {
    let prior_mask = shard.treatments.current_mask(person);
    if shard.treatments.start(person, drug, 25_550, 1.0) == TreatmentStartOutcome::Started {
        shard.current_state_drug_started(person, drug, prior_mask);
    }
}

/// Publishes an already-started route-test day after its production
/// mutations and returns the retained daily row while leaving the typed
/// current-state log available to its caller.
fn publish_route_test_current_state_day(shard: &mut GenotypeShard, epoch: u64) -> DailySummaryLog {
    shard.daily_summary_exchange.publish(
        shard.worker_id,
        epoch,
        &shard.daily_summary,
        [
            &shard.activity_sum_by_bacteria,
            &shard.max_activity_sum_by_bacteria,
            &shard.pure_activity_sum_by_bacteria,
            &shard.max_pure_activity_sum_by_bacteria,
            &shard.potential_activity_sum_by_bacteria,
            &shard.max_potential_activity_sum_by_bacteria,
        ],
    );
    shard.daily_summary_exchange.reduce(0);
    shard.daily_summary_exchange.commit(epoch);
    shard.daily_summary_exchange.take_log()
}

/// Sum current-state counts from independent final scans of each worker slab.
fn sum_schema6_output_scans(workers: &[GenotypeEpochWorkerReport]) -> DebugCurrentStateStocks {
    let first = workers.first().expect("at least one worker");
    let mut total = DebugCurrentStateStocks {
        clinically_infected_people: 0,
        on_drug_by_drug: vec![0; first.current_state_stocks.on_drug_by_drug.len()],
        infected_on_drug_by_pair: vec![
            0;
            first.current_state_stocks.infected_on_drug_by_pair.len()
        ],
        infected_on_any_drug_by_bacteria: vec![
            0;
            first
                .current_state_stocks
                .infected_on_any_drug_by_bacteria
                .len()
        ],
        infected_and_on_drug_people: 0,
        with_resistance_people: 0,
        infected_people_by_syndrome: vec![
            0;
            first
                .current_state_stocks
                .infected_people_by_syndrome
                .len()
        ],
        infections_by_bacteria_syndrome: vec![
            0;
            first
                .current_state_stocks
                .infections_by_bacteria_syndrome
                .len()
        ],
        on_drug_by_region_drug: vec![0; first.current_state_stocks.on_drug_by_region_drug.len()],
        living_by_region_age: vec![0; first.current_state_stocks.living_by_region_age.len()],
        hospitalized_by_region: vec![0; first.current_state_stocks.hospitalized_by_region.len()],
    };
    for worker in workers {
        let scan = &worker
            .schema6_output_oracle
            .as_ref()
            .expect("retained independent output oracle")
            .current_state;
        total.clinically_infected_people += scan.clinically_infected_people;
        for (cell, value) in total.on_drug_by_drug.iter_mut().zip(&scan.on_drug_by_drug) {
            *cell += value;
        }
        for (cell, value) in total
            .infected_on_drug_by_pair
            .iter_mut()
            .zip(&scan.infected_on_drug_by_pair)
        {
            *cell += value;
        }
        for (cell, value) in total
            .infected_on_any_drug_by_bacteria
            .iter_mut()
            .zip(&scan.infected_on_any_drug_by_bacteria)
        {
            *cell += value;
        }
        total.infected_and_on_drug_people += scan.infected_and_on_drug_people;
        total.with_resistance_people += scan.with_resistance_people;
        for (cell, value) in total
            .infected_people_by_syndrome
            .iter_mut()
            .zip(&scan.infected_people_by_syndrome)
        {
            *cell += value;
        }
        for (cell, value) in total
            .infections_by_bacteria_syndrome
            .iter_mut()
            .zip(&scan.infections_by_bacteria_syndrome)
        {
            *cell += value;
        }
        for (cell, value) in total
            .on_drug_by_region_drug
            .iter_mut()
            .zip(&scan.on_drug_by_region_drug)
        {
            *cell += value;
        }
        for (cell, value) in total
            .living_by_region_age
            .iter_mut()
            .zip(&scan.living_by_region_age)
        {
            *cell += value;
        }
        for (cell, value) in total
            .hospitalized_by_region
            .iter_mut()
            .zip(&scan.hospitalized_by_region)
        {
            *cell += value;
        }
    }
    total
}

fn matched_baseline_comparison_config(
    worker_count: usize,
    worker_population_weights: Option<Vec<u32>>,
    seed: u64,
    people: usize,
) -> GenotypeEpochRuntimeConfig {
    let mut config = matched_baseline_runtime_config(people, worker_count, seed);
    config.worker_population_weights = worker_population_weights;
    config
}

// Day zero is a valid event day.

// ------------------------------------------------------------------
// Compare daily projections at matching phases.
// ------------------------------------------------------------------

/// Carry the fixture kind with the post-frontier evidence so the
/// finalizer can validate the paired daily projections.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DayFixtureKind {
    DayZeroJourneys,
    UnknownInitialLifecycle,
    /// The source-bound treated stable-day comparison has no post-infection
    /// schedule, so the evaluator does not apply.
    #[cfg(all(
        feature = "native-c-kernels",
        target_arch = "x86_64",
        target_os = "linux"
    ))]
    StableDayTreatedParity,
}

/// Child-module privacy boundary for the post-frontier evidence: the
/// surrounding tests module can hold, pass, and read the evidence only
/// through the narrow accessors below. The typed step witnesses and the
/// construction route are private to this child module, so no caller can
/// construct, default, flag, or bless substitute evidence.
mod post_frontier_evidence {
    use super::*;

    /// Typed witness that every required daily frontier finish ran.
    struct FrontiersFinished;

    /// Typed witness that exactly one fixture-appropriate
    /// `progress_microbiomes` ran.
    struct ProgressedOnce;

    /// Typed reconciliation disposition: applied, or explicitly not
    /// configured for this fixture/configuration.
    #[derive(Debug, PartialEq, Eq)]
    enum ReconciliationDisposition {
        Applied,
        NotConfigured,
    }

    /// The unknown-initial fixture (D) requires an exact `(0, 0)` result.
    /// The evaluator does not apply to the day-zero journeys (C) or the
    /// treated stable-day comparison.
    #[derive(Debug, PartialEq, Eq)]
    enum EvaluatorDisposition {
        AppliedNegative,
        NotApplicable,
    }

    /// Opaque typed evidence that steps 5-8 of the production day order
    /// ran in order. Non-`Copy`, non-`Clone`, child-module-private typed
    /// step states: no booleans, no `Option<bool>`, no integer flags, no
    /// caller claims, no `Default`, and no public/unchecked constructor
    /// or validation method that blesses caller-supplied state.
    pub(super) struct PostFrontierCompletion {
        epoch: u64,
        fixture: DayFixtureKind,
        frontiers: FrontiersFinished,
        progression: ProgressedOnce,
        reconciliation: ReconciliationDisposition,
        evaluator: EvaluatorDisposition,
    }

    impl PostFrontierCompletion {
        pub(super) fn epoch(&self) -> u64 {
            self.epoch
        }

        pub(super) fn fixture(&self) -> DayFixtureKind {
            self.fixture
        }

        pub(super) fn steps_completed(&self) -> bool {
            matches!(self.frontiers, FrontiersFinished)
                && matches!(self.progression, ProgressedOnce)
        }

        pub(super) fn reconciliation_applied(&self) -> bool {
            matches!(self.reconciliation, ReconciliationDisposition::Applied)
        }

        pub(super) fn evaluator_applied_negative(&self) -> bool {
            matches!(self.evaluator, EvaluatorDisposition::AppliedNegative)
        }

        pub(super) fn evaluator_not_applicable(&self) -> bool {
            matches!(self.evaluator, EvaluatorDisposition::NotApplicable)
        }
    }

    /// Construct evidence only after finishing all daily frontiers,
    /// calling `progress_microbiomes` exactly once for the fixture and
    /// performing deferred carrier reconciliation when configured.
    /// The unknown-initial fixture (D) also requires the negative evaluator
    /// to return exactly `(0, 0)`. The day-zero journeys (C) and treated
    /// stable-day comparison skip that evaluator. Return only after all
    /// required checks succeed, without replaying any of these steps.
    pub(super) fn complete(
        shard: &mut GenotypeShard,
        epoch: u64,
        fixture: DayFixtureKind,
        seed: u64,
    ) -> ((u64, u64, u64, u64, u64, u64), PostFrontierCompletion) {
        shard.finish_daily_flow_frontiers();
        let progression = shard.progress_microbiomes(epoch, seed, 0);
        let reconciliation = if shard.deferred_carrier_reconciliation {
            shard.reconcile_infection_carriage();
            ReconciliationDisposition::Applied
        } else {
            ReconciliationDisposition::NotConfigured
        };
        let evaluator = if matches!(fixture, DayFixtureKind::UnknownInitialLifecycle) {
            // Fail-closed negative evaluator: any unexpected valid due
            // record would contribute one evaluation and fail the exact
            // `(0, 0)` requirement; `None` is forbidden because it would
            // silently continue without evaluation.
            assert_eq!(
                shard
                    .post_infection_evaluations
                    .evaluate_due(epoch, |_person, _start| Some(false)),
                (0, 0),
                "the original unknown-date record is never scheduled"
            );
            EvaluatorDisposition::AppliedNegative
        } else {
            EvaluatorDisposition::NotApplicable
        };
        (
            progression,
            PostFrontierCompletion {
                epoch,
                fixture,
                frontiers: FrontiersFinished,
                progression: ProgressedOnce,
                reconciliation,
                evaluator,
            },
        )
    }
}

use post_frontier_evidence::PostFrontierCompletion;

/// Exhaustive scalar order for the normalized committed daily row; the
/// array length is the enum's own `COUNT`, so no variant can be missed.
const DAILY_SCALAR_ORDER: [DailyScalar; DailyScalar::COUNT] = [
    DailyScalar::TotalPopulation,
    DailyScalar::UnbornPopulation,
    DailyScalar::Births,
    DailyScalar::TotalDeaths,
    DailyScalar::DeathsBackground,
    DailyScalar::DeathsSepsis,
    DailyScalar::DeathsInfectionNonSepsis,
    DailyScalar::DeathsDrugToxicity,
    DailyScalar::TotalCurrentlyInfected,
    DailyScalar::CurrentlyTakingDrugCount,
    DailyScalar::TakingTwoDrugsCount,
    DailyScalar::NumberInHospital,
    DailyScalar::NumberSeverelyImmunosuppressed,
    DailyScalar::NumberWithSepsis,
    DailyScalar::NumberWithAnyBacteriaMicrobiome,
    DailyScalar::NewlyInfectedCount,
    DailyScalar::NewDrugInitiationsCount,
    DailyScalar::NewDrugInitiationsCountInfected,
    DailyScalar::DrugStopsDueToToxicity,
    DailyScalar::InfectionAcquisitionEvents,
    DailyScalar::InfectionsPrevented,
    DailyScalar::MicrobiomeAcquisitionEvents,
    DailyScalar::MicrobiomeClearanceEvents,
    DailyScalar::DeathsSepsisModelScope,
    DailyScalar::DeathsInfectionNonSepsisModelScope,
    DailyScalar::Infected10DaysCount,
    DailyScalar::Infected21DaysCount,
    DailyScalar::CurrentlyTakingDrugCountEmpiric,
    DailyScalar::CurrentlyTakingDrugCountTargeted,
    DailyScalar::CurrentlyTakingDrugCountProphylaxis,
    DailyScalar::CurrentlyTakingDrugCountOther,
    DailyScalar::CurrentlyTakingDrugCountOtherNoActiveModelledInfection,
    DailyScalar::CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection,
    DailyScalar::CurrentlyTakingDrugCountOtherUnknownOrLegacy,
    DailyScalar::SepsisEpisodeOnsetPeopleCount,
    DailyScalar::LocalPersistenceIncorporationsInfection,
    DailyScalar::LocalPersistenceIncorporationsCarriage,
    DailyScalar::InHospitalBeforeMortality,
    DailyScalar::InHospitalWithActiveInfection,
    DailyScalar::WithSeriousUnderlyingIllness,
    DailyScalar::InHospitalWithSeriousUnderlyingIllness,
    DailyScalar::DeathsBackgroundInHospital,
    DailyScalar::DeathsBackgroundInHospitalWithActiveInfection,
    DailyScalar::DeathsInfectionInHospital,
    DailyScalar::DeathsWithSeriousUnderlyingIllness,
    DailyScalar::InpatientAntibioticUsers,
    DailyScalar::InpatientAntibioticDrugDays,
    DailyScalar::InpatientMultipleAntibioticUsers,
    DailyScalar::AntibioticCourseStarts,
    DailyScalar::HospitalAdmissionsOrdinary,
    DailyScalar::HospitalAdmissionsDrugTriggered,
];

/// Exhaustive per-bacteria count order for the normalized committed
/// daily row; the array length is the enum's own `COUNT`.
const DAILY_BACTERIA_COUNT_ORDER: [DailyBacteriaCount; DailyBacteriaCount::COUNT] = [
    DailyBacteriaCount::Infections,
    DailyBacteriaCount::MicrobiomePresence,
    DailyBacteriaCount::MicrobiomeResistantPresence,
    DailyBacteriaCount::SymptomaticInfections,
    DailyBacteriaCount::SepsisInfections,
    DailyBacteriaCount::NewlyInfected,
    DailyBacteriaCount::InfectionsPrevented,
    DailyBacteriaCount::NewSepsisCases,
    DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug,
    DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug,
    DailyBacteriaCount::MicrobiomeClearancesOnDrug,
    DailyBacteriaCount::MicrobiomeClearancesOffDrug,
    DailyBacteriaCount::Deaths,
    DailyBacteriaCount::DeathsUnder5,
    DailyBacteriaCount::DeathsOver65,
    DailyBacteriaCount::DeathsHospitalAcquired,
    DailyBacteriaCount::DeathsCommunityAcquired,
    DailyBacteriaCount::InfectionResolutions,
    DailyBacteriaCount::DrugFailures,
    DailyBacteriaCount::CarrierAtRiskPersonDays,
    DailyBacteriaCount::NonCarrierAtRiskPersonDays,
];

/// Exhaustive B17 distinct-person acquisition order.
const DAILY_ACQUISITION_SCALAR_ORDER: [DailyAcquisitionScalar; DailyAcquisitionScalar::COUNT] = [
    DailyAcquisitionScalar::PeopleWithAnyResistance,
    DailyAcquisitionScalar::PeopleWithSeriousResistance,
    DailyAcquisitionScalar::PeopleSeriousResistanceMarkerEligible,
];

/// Exhaustive S26-S29/S53-S56/S87-S88 event-vector order.
const DAILY_ACQUISITION_BACTERIA_ORDER: [DailyAcquisitionBacteriaCount;
    DailyAcquisitionBacteriaCount::COUNT] = [
    DailyAcquisitionBacteriaCount::PreexistingCarrierEvents,
    DailyAcquisitionBacteriaCount::PreexistingNonCarrierEvents,
    DailyAcquisitionBacteriaCount::AnyResistancePreexistingCarrierEvents,
    DailyAcquisitionBacteriaCount::AnyResistancePreexistingNonCarrierEvents,
    DailyAcquisitionBacteriaCount::CarrierAtAcquisitionEvents,
    DailyAcquisitionBacteriaCount::NonCarrierAtAcquisitionEvents,
    DailyAcquisitionBacteriaCount::Under5Events,
    DailyAcquisitionBacteriaCount::Over65Events,
    DailyAcquisitionBacteriaCount::AnyResistanceHospitalEvents,
    DailyAcquisitionBacteriaCount::AnyResistanceCommunityEvents,
];

/// Exact exhaustive regional death-cause ordering.
const DAILY_DEATH_CAUSE_ORDER: [DailyDeathCause; DailyDeathCause::COUNT] = [
    DailyDeathCause::Background,
    DailyDeathCause::Sepsis,
    DailyDeathCause::InfectionNonSepsis,
    DailyDeathCause::DrugToxicity,
];

/// Exact exhaustive syndrome-death plane ordering.
const DAILY_SYNDROME_DEATH_CAUSE_ORDER: [DailySyndromeDeathCause; DailySyndromeDeathCause::COUNT] = [
    DailySyndromeDeathCause::Sepsis,
    DailySyndromeDeathCause::InfectionNonSepsis,
];

/// The eight real infection-context fields in exact exhaustive enum
/// order. There is no ninth field: non-resistant planes are derived
/// arithmetically, never named as enum variants.
const DAILY_INFECTION_CONTEXT_FIELD_ORDER: [DailyInfectionContextField; 8] = [
    DailyInfectionContextField::CarrierInfections,
    DailyInfectionContextField::NonCarrierInfections,
    DailyInfectionContextField::CurrentlyHospitalizedInfections,
    DailyInfectionContextField::CurrentlyCommunityInfections,
    DailyInfectionContextField::ResistantCarrierInfections,
    DailyInfectionContextField::ResistantNonCarrierInfections,
    DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
    DailyInfectionContextField::ResistantCurrentlyCommunityInfections,
];

/// Which schedule event kind a projected wheel entry belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum WheelEventKind {
    Clearance,
    Resistance,
}

/// One projected wheel entry of the complete global multiset, with
/// every real declared field represented: the owning wheel supplies the
/// event kind, the real bacteria count decodes pair into entity/kind,
/// and cfg-specific joins attach the scheduled generation (versioned
/// lanes), the decoded pair's cfg-appropriate current owner version
/// (`None` while the pair is inactive and in every non-versioned lane),
/// the exact current resistance scheduling context of the decoded pair
/// (non-versioned lanes: the stored context while occupied; versioned
/// lanes: the decoded occupied person's actual per-person context from
/// `microbiome_resistance_context_by_person`, independent of owner
/// version and caller state — clearance rows never invent one), and the
/// explicit scheduled-versus-current owner relation. Duplicates are
/// preserved. The derived total ordering follows declaration order over
/// every field.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct WheelEntryProjection {
    event: WheelEventKind,
    pair: u32,
    entity: usize,
    kind: usize,
    due: u32,
    version: Option<u16>,
    context: Option<u32>,
    owner_version: Option<u16>,
    scheduled_is_current: Option<bool>,
}

/// One normalized pending-acquisition record with every real
/// route-neutral field, not merely a queue length.
#[derive(Debug, Clone, PartialEq)]
struct PendingAcquisitionProjection {
    mask: u64,
    person: u32,
    clearance_due: u32,
    profile: u32,
    bacteria: u8,
    resistance_dynamic: bool,
    from_local_persistence: bool,
}

/// Complete declared route-neutral carriage/schedule/maintained state
/// for one `(entity, kind)` pair. The payload is
/// `Some((mask, profile id, acquired day))` only while the pair is
/// occupied; an inactive pair projects an explicit `None` built WITHOUT
/// calling `mask`, `profile`, `acquired_day`, or any other active-only
/// logical accessor.
#[derive(Debug, Clone, PartialEq)]
struct MicrobiomeRouteProjection {
    entity: usize,
    kind: usize,
    occupied: bool,
    payload: Option<(u64, u32, u32)>,
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    clearance_due: Option<u32>,
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    resistance_due: Option<u32>,
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    resistance_context: Option<u32>,
    #[cfg(feature = "v3-versioned-pair-events")]
    clearance_version: Option<u16>,
    #[cfg(feature = "v3-versioned-pair-events")]
    resistance_version: Option<u16>,
    #[cfg(feature = "v3-versioned-pair-events")]
    clearance_wheel_entry_count: usize,
    #[cfg(feature = "v3-versioned-pair-events")]
    resistance_wheel_entry_count: usize,
    wheel_entries: Vec<WheelEntryProjection>,
    pending_records: Vec<PendingAcquisitionProjection>,
    has_microbiome: bool,
    person_bacteria_mask: u64,
    maintained_presence: u64,
    maintained_resistant_presence: u64,
    maintained_presence_by_bacteria: Vec<u64>,
    maintained_resistant_presence_by_bacteria: Vec<u64>,
    microbiomes_len: usize,
    normalized_state: Vec<(usize, usize, u64, u32)>,
}

/// The exact decode/bounds function used by both cfg wheel-projection
/// lanes: decode an encoded pair through the caller-supplied exact
/// runtime bacteria count with fail-closed entity/kind bounds
/// validation, before any active-only accessor. The count is the exact
/// runtime program count, never a hard-coded roster.
fn decode_wheel_projection_pair(pair: u32, people: usize, bacteria_count: usize) -> (usize, usize) {
    assert!(
        bacteria_count > 0,
        "v3 wheel projection requires a nonzero program bacteria count before decoding"
    );
    let (entity, kind) = split_microbiome_pair(pair, bacteria_count);
    assert!(
        entity < people && kind < bacteria_count,
        "v3 wheel projection pair out of bounds: pair {pair} -> ({entity}, {kind})"
    );
    (entity, kind)
}

/// Capture the complete declared route-neutral state for
/// `(entity, kind)`: identity, occupancy plus occupancy-tagged logical
/// payload, exact non-versioned stored clearance due and resistance
/// due/context or exact versioned ownership counters, the complete
/// global duplicate-preserving clearance/resistance wheel-entry multiset
/// from the real read-only wheel projections (every entry of both
/// wheels, decoded through the real bacteria count with bounds
/// validation; the owning wheel supplies each event kind; non-versioned
/// resistance entries join the exact stored context only while
/// occupied), the complete normalized global pending-acquisition
/// multiset (canonical per-field order, never deduplicated), pair
/// presence, per-person any-microbiome state, target-kind maintained
/// presence and resistant-presence counts plus the complete
/// per-bacterium maintained-presence and maintained-resistant-presence
/// vectors, total store length, and the complete normalized occupied
/// state. Active-only accessors are consulted only after occupancy is
/// proven. Target pins remain as additional assertions, never as the
/// source of the global evidence.
fn capture_microbiome_route_projection(
    shard: &GenotypeShard,
    entity: usize,
    kind: usize,
    current_day: u64,
) -> MicrobiomeRouteProjection {
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let _ = current_day;
    let pair = microbiome_pair(entity, kind, shard.program.bacteria_count());
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let _ = pair;
    let occupied = shard.microbiomes.contains(entity, kind);
    let payload = occupied.then(|| {
        (
            shard.microbiomes.mask(entity, kind),
            shard.microbiomes.profile(entity, kind).as_u32(),
            shard.microbiomes.acquired_day(entity, kind),
        )
    });
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let (clearance_due, resistance_due, resistance_context) = if occupied {
        (
            Some(shard.microbiomes.clearance_due(entity, kind)),
            Some(shard.microbiomes.reversion_due(entity, kind)),
            Some(shard.microbiomes.resistance_schedule(entity, kind).1),
        )
    } else {
        (None, None, None)
    };
    #[cfg(feature = "v3-versioned-pair-events")]
    let (clearance_version, resistance_version) = if occupied {
        (
            Some(shard.microbiomes.clearance_version(entity, kind)),
            Some(shard.microbiomes.resistance_version(entity, kind)),
        )
    } else {
        (None, None)
    };
    #[cfg(feature = "v3-versioned-pair-events")]
    let (clearance_wheel_entry_count, resistance_wheel_entry_count) = (
        shard.microbiome_clearance_wheel.pair_entry_count(pair),
        shard.microbiome_resistance_wheel.pair_entry_count(pair),
    );
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let wheel_entries = {
        let bacteria_count = shard.program.bacteria_count();
        let people = shard.people;
        // The complete global duplicate-preserving multiset: every entry
        // of both wheels, decoded through the real bacteria count, with
        // stale, duplicate, and unexpected non-target entries preserved
        // and cfg-specific logical joins — never filtered to the target.
        // Non-versioned lanes have no owner versions and no generations,
        // so ownership and relation fields are explicit `None` and only
        // the resistance rows of occupied pairs join the exact stored
        // context (the accessor is active-only).
        let mut entries: Vec<WheelEntryProjection> = shard
            .microbiome_clearance_wheel
            .projected_entries_for_test()
            .into_iter()
            .map(|(pair, due)| {
                let (entity, kind) = decode_wheel_projection_pair(pair, people, bacteria_count);
                WheelEntryProjection {
                    event: WheelEventKind::Clearance,
                    pair,
                    entity,
                    kind,
                    due,
                    version: None,
                    context: None,
                    owner_version: None,
                    scheduled_is_current: None,
                }
            })
            .chain(
                shard
                    .microbiome_resistance_wheel
                    .projected_entries_for_test()
                    .into_iter()
                    .map(|(pair, due)| {
                        let (entity, kind) =
                            decode_wheel_projection_pair(pair, people, bacteria_count);
                        // cfg-specific logical join: the exact stored
                        // resistance context only while the pair is
                        // occupied (the accessor is active-only).
                        let context = shard
                            .microbiomes
                            .contains(entity, kind)
                            .then(|| shard.microbiomes.resistance_schedule(entity, kind).1);
                        WheelEntryProjection {
                            event: WheelEventKind::Resistance,
                            pair,
                            entity,
                            kind,
                            due,
                            version: None,
                            context,
                            owner_version: None,
                            scheduled_is_current: None,
                        }
                    }),
            )
            .collect();
        // Canonical order over every projected field in declaration
        // order (the derived total ordering); duplicate multiplicity is
        // preserved (no deduplication anywhere).
        entries.sort();
        entries
    };
    #[cfg(feature = "v3-versioned-pair-events")]
    let wheel_entries = {
        let bacteria_count = shard.program.bacteria_count();
        let people = shard.people;
        // The complete global duplicate-preserving multiset: every entry
        // of both wheels, decoded through the real bacteria count, with
        // stale, duplicate, and unexpected non-target entries preserved.
        // Every logical field beyond event/pair/due/scheduled generation
        // joins from the actual decoded pair, never from the caller
        // target: the cfg-appropriate current owner version (explicit
        // `None` while inactive), the decoded occupied person's actual
        // per-person resistance scheduling context (clearance rows
        // never invent one), and the explicit scheduled-versus-current
        // owner relation.
        let mut entries: Vec<WheelEntryProjection> = shard
            .microbiome_clearance_wheel
            .projected_entries_for_test(current_day)
            .into_iter()
            .map(|(pair, due, version)| {
                let (entity, kind) = decode_wheel_projection_pair(pair, people, bacteria_count);
                let owner_version = shard
                    .microbiomes
                    .contains(entity, kind)
                    .then(|| shard.microbiomes.clearance_version(entity, kind));
                WheelEntryProjection {
                    event: WheelEventKind::Clearance,
                    pair,
                    entity,
                    kind,
                    due,
                    version: Some(version),
                    context: None,
                    owner_version,
                    scheduled_is_current: Some(
                        owner_version.is_some_and(|current| current == version),
                    ),
                }
            })
            .chain(
                shard
                    .microbiome_resistance_wheel
                    .projected_entries_for_test(current_day)
                    .into_iter()
                    .map(|(pair, due, version)| {
                        let (entity, kind) =
                            decode_wheel_projection_pair(pair, people, bacteria_count);
                        let occupied = shard.microbiomes.contains(entity, kind);
                        let owner_version =
                            occupied.then(|| shard.microbiomes.resistance_version(entity, kind));
                        WheelEntryProjection {
                            event: WheelEventKind::Resistance,
                            pair,
                            entity,
                            kind,
                            due,
                            version: Some(version),
                            // The decoded occupied person's actual
                            // current resistance scheduling context,
                            // independent of owner version and caller
                            // state; explicit `None` while inactive.
                            context: occupied
                                .then(|| shard.microbiome_resistance_context_by_person[entity]),
                            owner_version,
                            scheduled_is_current: Some(
                                owner_version.is_some_and(|current| current == version),
                            ),
                        }
                    }),
            )
            .collect();
        // Canonical order over every projected field in declaration
        // order (the derived total ordering); duplicate multiplicity is
        // preserved (no deduplication anywhere).
        entries.sort();
        entries
    };
    let mut pending_records: Vec<PendingAcquisitionProjection> = shard
        .pending_microbiome_acquisitions
        .iter()
        .map(|pending| PendingAcquisitionProjection {
            mask: pending.mask,
            person: pending.person,
            clearance_due: pending.clearance_due,
            profile: pending.profile.as_u32(),
            bacteria: pending.bacteria,
            resistance_dynamic: pending.resistance_dynamic,
            from_local_persistence: pending.from_local_persistence,
        })
        .collect();
    // The complete normalized global pending multiset: canonical order
    // over every projected field, never deduplicated, never filtered.
    pending_records.sort_by(|left, right| {
        (
            left.person,
            left.bacteria,
            left.mask,
            left.clearance_due,
            left.profile,
            left.resistance_dynamic,
            left.from_local_persistence,
        )
            .cmp(&(
                right.person,
                right.bacteria,
                right.mask,
                right.clearance_due,
                right.profile,
                right.resistance_dynamic,
                right.from_local_persistence,
            ))
    });
    MicrobiomeRouteProjection {
        entity,
        kind,
        occupied,
        payload,
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        clearance_due,
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        resistance_due,
        #[cfg(not(feature = "v3-versioned-pair-events"))]
        resistance_context,
        #[cfg(feature = "v3-versioned-pair-events")]
        clearance_version,
        #[cfg(feature = "v3-versioned-pair-events")]
        resistance_version,
        #[cfg(feature = "v3-versioned-pair-events")]
        clearance_wheel_entry_count,
        #[cfg(feature = "v3-versioned-pair-events")]
        resistance_wheel_entry_count,
        wheel_entries,
        pending_records,
        has_microbiome: shard.acquisition_population.has_microbiome(kind, entity),
        person_bacteria_mask: shard.microbiomes.bacteria_mask(entity),
        maintained_presence: shard
            .acquisition_population
            .microbiome_counts()
            .nth(kind)
            .expect("a maintained presence count for the target kind"),
        maintained_resistant_presence: shard
            .microbiome_genotypes
            .resistant_record_counts()
            .nth(kind)
            .expect("a maintained resistant-presence count for the target kind"),
        maintained_presence_by_bacteria: shard.acquisition_population.microbiome_counts().collect(),
        maintained_resistant_presence_by_bacteria: shard
            .microbiome_genotypes
            .resistant_record_counts()
            .collect(),
        microbiomes_len: shard.microbiomes.len(),
        normalized_state: normalized_microbiome_state(shard),
    }
}

/// Eight field-separated full-bacteria context vectors in the exact
/// exhaustive enum order, plus the context-row epoch. Never flattened
/// and never replaced by a fingerprint.
#[derive(Debug, Clone, PartialEq)]
struct CommittedContextProjection {
    epoch: u64,
    carrier: Vec<u64>,
    non_carrier: Vec<u64>,
    currently_hospitalized: Vec<u64>,
    currently_community: Vec<u64>,
    resistant_carrier: Vec<u64>,
    resistant_non_carrier: Vec<u64>,
    resistant_currently_hospitalized: Vec<u64>,
    resistant_currently_community: Vec<u64>,
}

fn committed_context_projection(
    row: DailyInfectionContextSummaryRow<'_>,
) -> CommittedContextProjection {
    assert_eq!(DAILY_INFECTION_CONTEXT_FIELD_ORDER.len(), 8);
    assert_eq!(DailyInfectionContextField::COUNT, 8);
    CommittedContextProjection {
        epoch: row.epoch(),
        carrier: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[0])
            .to_vec(),
        non_carrier: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[1])
            .to_vec(),
        currently_hospitalized: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[2])
            .to_vec(),
        currently_community: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[3])
            .to_vec(),
        resistant_carrier: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[4])
            .to_vec(),
        resistant_non_carrier: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[5])
            .to_vec(),
        resistant_currently_hospitalized: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[6])
            .to_vec(),
        resistant_currently_community: row
            .by_bacteria(DAILY_INFECTION_CONTEXT_FIELD_ORDER[7])
            .to_vec(),
    }
}

/// Complete post-day declared route-neutral state, exactly one
/// normalized `DailySummaryLog` row (epoch, every `DailyScalar` in an
/// exhaustive array, every full-bacteria vector for every
/// `DailyBacteriaCount` in an exhaustive array), and one
/// `CommittedContextProjection` from exactly one
/// `DailyInfectionContextSummaryLog` row. The scalar target kind and
/// the normalized per-kind vectors stay separately named everywhere.
#[derive(Debug, Clone, PartialEq)]
struct CommittedDailyProjection {
    state: MicrobiomeRouteProjection,
    epoch: u64,
    scalars: [u64; DailyScalar::COUNT],
    bacteria_counts: Vec<Vec<u64>>,
    context: CommittedContextProjection,
}

/// Named typed record projection for the original infection: every real
/// declared route-neutral slab field individually, with the carrier bit
/// and the masked non-carrier flag bits as separate named fields. The
/// slab record has no generation field and none is invented; the whole
/// clinical-flag word is never compared for equality.
#[derive(Debug, Clone, PartialEq)]
struct NamedInfectionRecordProjection {
    person: u64,
    stream: u64,
    any_mask: u64,
    majority_mask: u64,
    profile: u64,
    syndrome: u64,
    level_bits: u64,
    baseline_change_bits: u64,
    response_multiplier_bits: u64,
    level_at_treatment_start_bits: u64,
    days_on_treatment: u64,
    treatment_failure_assessed: u64,
    treatment_tracking_position: u64,
    drug_stopped_with_infection_day: u64,
    level_at_drug_cessation_bits: u64,
    stopped_drug: u64,
    restart_window_assessed: u64,
    restart_tracking_position: u64,
    antibiotic_effect_bits: u64,
    resistance_activity_eligible_day: u64,
    clearance_base_log_odds_bits: u64,
    clearance_duration_days: u64,
    carrier: bool,
    non_carrier_flags: u8,
    sepsis_duration_days: u64,
    diagnostic_slot: u64,
    person_link: u64,
}

fn named_infection_record_projection(
    shard: &GenotypeShard,
    bacteria: usize,
    record: usize,
) -> NamedInfectionRecordProjection {
    let slab = &shard.infections[bacteria];
    let flags = slab.clinical_flags[record];
    NamedInfectionRecordProjection {
        person: u64::from(slab.person[record]),
        stream: slab.stream[record],
        any_mask: slab.any_mask[record],
        majority_mask: slab.majority_mask[record],
        profile: u64::from(slab.profile[record].as_u32()),
        syndrome: u64::from(slab.syndrome[record]),
        level_bits: slab.level[record].to_bits(),
        baseline_change_bits: slab.baseline_change[record].to_bits(),
        response_multiplier_bits: slab.response_multiplier[record].to_bits(),
        level_at_treatment_start_bits: slab.level_at_treatment_start[record].to_bits(),
        days_on_treatment: slab.days_on_treatment[record] as u64,
        treatment_failure_assessed: u64::from(slab.treatment_failure_assessed[record]),
        treatment_tracking_position: u64::from(slab.treatment_tracking_position[record]),
        drug_stopped_with_infection_day: slab.drug_stopped_with_infection_day[record] as u64,
        level_at_drug_cessation_bits: slab.level_at_drug_cessation[record].to_bits(),
        stopped_drug: u64::from(slab.stopped_drug[record]),
        restart_window_assessed: u64::from(slab.restart_window_assessed[record]),
        restart_tracking_position: u64::from(slab.restart_tracking_position[record]),
        antibiotic_effect_bits: slab.antibiotic_effect[record].to_bits(),
        resistance_activity_eligible_day: u64::from(slab.resistance_activity_eligible_day[record]),
        clearance_base_log_odds_bits: slab.clearance_base_log_odds[record].to_bits(),
        clearance_duration_days: u64::from(slab.clearance_duration_days[record]),
        carrier: flags & INFECTION_CARRIER != 0,
        non_carrier_flags: flags & !INFECTION_CARRIER,
        sepsis_duration_days: u64::from(slab.sepsis_duration_days[record]),
        diagnostic_slot: u64::from(slab.diagnostic_slot[record]),
        person_link: u64::from(slab.person_link[record]),
    }
}

/// Complete named typed projection of one nested generation report:
/// every declared field, in declaration order, never a positional
/// unlabelled integer vector.
#[derive(Debug, Clone, PartialEq)]
struct GenerationReportProjection {
    groups_visited: u64,
    envelope_candidates: u64,
    eligible_candidates: u64,
    base_candidates: u64,
    correction_candidates: u64,
    exact_probability_evaluations: u64,
    events: u64,
}

impl GenerationReportProjection {
    fn capture(report: &AcquisitionGenerationReport) -> Self {
        Self {
            groups_visited: report.groups_visited,
            envelope_candidates: report.envelope_candidates,
            eligible_candidates: report.eligible_candidates,
            base_candidates: report.base_candidates,
            correction_candidates: report.correction_candidates,
            exact_probability_evaluations: report.exact_probability_evaluations,
            events: report.events,
        }
    }
}

/// Steps 5-8 of the production day order through the sole evidence
/// construction route (frontier finishing, exactly one progression,
/// conditional deferred reconciliation, conditional D negative
/// evaluator). Returns the route-neutral progression output and the
/// opaque typed evidence; nothing is replayed by the finalizer.
fn complete_post_frontier_work(
    shard: &mut GenotypeShard,
    epoch: u64,
    fixture: DayFixtureKind,
    seed: u64,
) -> ((u64, u64, u64, u64, u64, u64), PostFrontierCompletion) {
    post_frontier_evidence::complete(shard, epoch, fixture, seed)
}

/// Steps 9-10 of the production day order: finish the daily summary,
/// then publish, reduce, and commit through the real one-worker
/// `DailySummaryExchange` path with infection-context persistence, then
/// drain exactly one `DailySummaryLog` row through `take_log()` and
/// exactly one `DailyInfectionContextSummaryLog` row through
/// `take_infection_context_log()`. Consumes and validates the exact
/// typed evidence — epoch, fixture kind, and the reconciliation and
/// evaluator dispositions — and performs only this summary-finish and
/// paired-log commit tail.
fn finalize_committed_day(
    shard: &mut GenotypeShard,
    evidence: PostFrontierCompletion,
    fixture: DayFixtureKind,
    expected_epoch: u64,
    target_entity: usize,
    target_bacteria: usize,
) -> CommittedDailyProjection {
    assert_eq!(
        evidence.fixture(),
        fixture,
        "the evidence fixture kind must match"
    );
    assert_eq!(
        evidence.epoch(),
        expected_epoch,
        "the evidence epoch must match the day being finalized"
    );
    assert!(
        evidence.steps_completed(),
        "the evidence must carry the completed frontiers and progression steps"
    );
    assert_eq!(
        evidence.reconciliation_applied(),
        shard.deferred_carrier_reconciliation,
        "the reconciliation disposition must match the fixture configuration"
    );
    match fixture {
        DayFixtureKind::UnknownInitialLifecycle => {
            assert!(
                evidence.reconciliation_applied(),
                "D requires the applied reconciliation disposition"
            );
            assert!(
                evidence.evaluator_applied_negative(),
                "D requires the applied negative evaluator disposition"
            );
        }
        DayFixtureKind::DayZeroJourneys => assert!(
            evidence.evaluator_not_applicable(),
            "C requires the not-applicable evaluator disposition"
        ),
        #[cfg(all(
            feature = "native-c-kernels",
            target_arch = "x86_64",
            target_os = "linux"
        ))]
        DayFixtureKind::StableDayTreatedParity => assert!(
            evidence.evaluator_not_applicable(),
            "R3B3 requires the not-applicable evaluator disposition"
        ),
    }
    let epoch = evidence.epoch();
    shard.finish_daily_summary(epoch);
    shard.daily_summary_exchange.publish(
        shard.worker_id,
        epoch,
        &shard.daily_summary,
        [
            &shard.activity_sum_by_bacteria,
            &shard.max_activity_sum_by_bacteria,
            &shard.pure_activity_sum_by_bacteria,
            &shard.max_pure_activity_sum_by_bacteria,
            &shard.potential_activity_sum_by_bacteria,
            &shard.max_potential_activity_sum_by_bacteria,
        ],
    );
    shard.daily_summary_exchange.reduce(0);
    shard.daily_summary_exchange.commit(epoch);
    let daily_log = shard.daily_summary_exchange.take_log();
    let context_log = shard.daily_summary_exchange.take_infection_context_log();
    assert_eq!(daily_log.len(), 1, "exactly one committed daily row");
    assert_eq!(context_log.len(), 1, "exactly one committed context row");
    let daily_row = daily_log.row(0).expect("the daily row exists at index 0");
    let context_row = context_log
        .row(0)
        .expect("the context row exists at index 0");
    assert_eq!(
        daily_row.epoch(),
        epoch,
        "the daily-row epoch is the requested epoch"
    );
    assert_eq!(
        context_row.epoch(),
        epoch,
        "the context-row epoch is the requested epoch"
    );
    assert_eq!(
        daily_row.epoch(),
        context_row.epoch(),
        "the two row epochs are equal"
    );
    assert!(daily_log.row(1).is_none(), "no second daily row");
    assert!(context_log.row(1).is_none(), "no second context row");
    assert_eq!(DAILY_SCALAR_ORDER.len(), DailyScalar::COUNT);
    let mut scalars = [0u64; DailyScalar::COUNT];
    for (index, &field) in DAILY_SCALAR_ORDER.iter().enumerate() {
        scalars[index] = daily_row.scalar(field);
    }
    assert_eq!(DAILY_BACTERIA_COUNT_ORDER.len(), DailyBacteriaCount::COUNT);
    let bacteria_counts = DAILY_BACTERIA_COUNT_ORDER
        .iter()
        .map(|&field| daily_row.by_bacteria(field).to_vec())
        .collect::<Vec<_>>();
    CommittedDailyProjection {
        state: capture_microbiome_route_projection(
            shard,
            target_entity,
            target_bacteria,
            expected_epoch,
        ),
        epoch: daily_row.epoch(),
        scalars,
        bacteria_counts,
        context: committed_context_projection(context_row),
    }
}

fn infection_record_projection(shard: &GenotypeShard, bacteria: usize, record: usize) -> Vec<u64> {
    let slab = &shard.infections[bacteria];
    vec![
        u64::from(slab.person[record]),
        slab.stream[record],
        slab.any_mask[record],
        slab.majority_mask[record],
        u64::from(slab.profile[record].as_u32()),
        u64::from(slab.syndrome[record]),
        slab.level[record].to_bits(),
        slab.baseline_change[record].to_bits(),
        slab.response_multiplier[record].to_bits(),
        slab.level_at_treatment_start[record].to_bits(),
        slab.days_on_treatment[record] as u64,
        u64::from(slab.treatment_failure_assessed[record]),
        u64::from(slab.treatment_tracking_position[record]),
        slab.drug_stopped_with_infection_day[record] as u64,
        slab.level_at_drug_cessation[record].to_bits(),
        u64::from(slab.stopped_drug[record]),
        u64::from(slab.restart_window_assessed[record]),
        u64::from(slab.restart_tracking_position[record]),
        slab.antibiotic_effect[record].to_bits(),
        u64::from(slab.resistance_activity_eligible_day[record]),
        slab.clearance_base_log_odds[record].to_bits(),
        u64::from(slab.clearance_duration_days[record]),
        u64::from(slab.clinical_flags[record]),
        u64::from(slab.sepsis_duration_days[record]),
        u64::from(slab.diagnostic_slot[record]),
        u64::from(slab.person_link[record]),
    ]
}

/// Compare only the logical fields of occupied microbiome pairs.
/// Inactive raw payloads have no bearing on route equality.
fn normalized_microbiome_state(shard: &GenotypeShard) -> Vec<(usize, usize, u64, u32)> {
    let bacteria_count = shard.program.bacteria_count();
    let mut state = (0..shard.people)
        .flat_map(|person| {
            (0..bacteria_count).filter_map(move |bacteria| {
                shard.microbiomes.contains(person, bacteria).then(|| {
                    (
                        person,
                        bacteria,
                        shard.microbiomes.mask(person, bacteria),
                        shard.microbiomes.acquired_day(person, bacteria),
                    )
                })
            })
        })
        .collect::<Vec<_>>();
    state.sort_unstable();
    state
}

/// Mirror the exact production identification commit (slot allocation,
/// record slot write, person counter, and the testing-summary
/// conditional), so the maintained identified state is
/// production-coherent.
fn under_care_identify(shard: &mut GenotypeShard, bacteria: usize, record: usize) {
    let person = shard.infections[bacteria].person[record] as usize;
    let slot = shard.diagnostics.allocate();
    shard.infections[bacteria].diagnostic_slot[record] = slot;
    shard.identified_infections_by_person[person] =
        shard.identified_infections_by_person[person].saturating_add(1);
    if shard.collect_testing_summary {
        shard.identified_records_by_bacteria[bacteria] += 1;
        shard.daily_summary_exchange.increment_testing_stock(
            shard.worker_id,
            DailyTestingField::IdentifiedInfections,
            bacteria,
        );
    }
}
