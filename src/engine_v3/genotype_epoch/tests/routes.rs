use super::*;

#[test]
fn regional_output_resolver_is_exact_stable_and_fails_closed() {
    let home = Region::Home as u8;
    for region in 0..V1_OUTPUT_REGION_COUNT as u8 {
        assert_eq!(resolved_v1_output_region(region, home, 71_003), region);
    }
    assert_eq!(resolved_v1_output_region(home, 4, 71_003), 4);

    let projected = resolved_v1_output_region(home, home, 71_003);
    assert!(usize::from(projected) < V1_OUTPUT_REGION_COUNT);
    assert_eq!(
        resolved_v1_output_region(home, home, 71_003),
        projected,
        "SyntheticStress projection must depend on stable global identity only"
    );

    assert!(
        std::panic::catch_unwind(|| { resolved_v1_output_region(home + 1, 0, 71_003) }).is_err()
    );
    assert!(
        std::panic::catch_unwind(|| { resolved_v1_output_region(home, home + 1, 71_003) }).is_err()
    );
}

#[test]
fn sepsis_onset_person_output_counts_only_the_zero_to_one_transition() {
    let layout = DailySummaryLayout::new(1);
    let mut daily = WorkerDailySummary::new(layout, 1, 1);
    daily.begin_day(true);
    let mut active_records = 0u8;
    let mut people = 0usize;

    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily, true);
    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily, true);

    assert_eq!(active_records, 2);
    assert_eq!(people, 1);
    assert_eq!(
        daily.scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        1,
        "B07 counts the person once when two bacteria become septic on one day"
    );
}

#[test]
fn sepsis_onset_person_output_ignores_onset_during_an_existing_episode() {
    let layout = DailySummaryLayout::new(1);
    let mut daily = WorkerDailySummary::new(layout, 1, 1);
    daily.begin_day(true);
    let mut active_records = 1u8;
    let mut people = 1usize;

    record_sepsis_onset_person(&mut active_records, &mut people, &mut daily, true);

    assert_eq!(active_records, 2);
    assert_eq!(people, 1);
    assert_eq!(
        daily.scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        0,
        "B07 excludes a new bacterium onset while the person already has an active episode"
    );
}

#[test]
fn acquired_profile_boundaries_strip_host_ineligible_mechanisms() {
    use crate::simulation::population::ResistanceMechanism;

    let program = V3ScientificProgram::from_default_store();
    let acquisition_program = AcquisitionProgram::from_default_store();
    let bacteria_index = |name: &str| {
        BACTERIA_LIST
            .iter()
            .position(|&bacteria| bacteria == name)
            .expect(name)
    };
    let mechanism_index = |mechanism: ResistanceMechanism| {
        ResistanceMechanism::all()
            .iter()
            .position(|&candidate| candidate == mechanism)
            .expect("mechanism should exist")
    };
    let escherichia_coli = bacteria_index("escherichia_coli");
    let klebsiella = bacteria_index("klebsiella_pneumoniae");
    let helicobacter_pylori = bacteria_index("helicobacter_pylori");
    let omp_k35_36 = mechanism_index(ResistanceMechanism::PorinLossOmpk35_36);
    let tet_16s = mechanism_index(ResistanceMechanism::Mutation16sRrnaTetracycline);
    let ctx_m = mechanism_index(ResistanceMechanism::EnzymeEsblCtxM);

    // OmpK35/36 is a Klebsiella-only host route: stripped from an E. coli
    // profile at every acquisition boundary, kept for K. pneumoniae.
    let profile = (1u64 << omp_k35_36) | (1u64 << ctx_m);
    assert_eq!(
        sanitize_acquired_profile(&program, &acquisition_program, escherichia_coli, profile),
        1u64 << ctx_m
    );
    assert_eq!(
        sanitize_acquired_profile(&program, &acquisition_program, klebsiella, profile),
        profile
    );

    // 16S rRNA tetracycline target mutation only exists in H. pylori.
    assert_eq!(
        sanitize_acquired_profile(
            &program,
            &acquisition_program,
            escherichia_coli,
            1u64 << tet_16s
        ),
        0
    );
    assert_eq!(
        sanitize_acquired_profile(
            &program,
            &acquisition_program,
            helicobacter_pylori,
            1u64 << tet_16s
        ),
        1u64 << tet_16s
    );

    // The boundary sanitize is exactly the canonical host mask everywhere.
    for bacteria in 0..program.bacteria_count() {
        assert_eq!(
            sanitize_acquired_profile(&program, &acquisition_program, bacteria, u64::MAX),
            program.host_eligible_mechanism_mask(bacteria),
            "boundary sanitize mismatch for {}",
            BACTERIA_LIST[bacteria]
        );
    }
}

#[cfg(feature = "v3-b17-mode-observer")]
fn normalized_b17_observer_report_projection(mut report: GenotypeEpochRunReport) -> String {
    report.b17_mode_observer = None;
    normalized_report_projection(report)
}

fn normalized_report_projection(mut report: GenotypeEpochRunReport) -> String {
    report.elapsed = Duration::ZERO;
    for worker in &mut report.workers {
        worker.mechanism_elapsed = Duration::ZERO;
        worker.hgt_elapsed = Duration::ZERO;
        worker.activity_elapsed = Duration::ZERO;
        worker.progression_elapsed = Duration::ZERO;
        worker.clinical_elapsed = Duration::ZERO;
        worker.treatment_elapsed = Duration::ZERO;
        worker.mortality_elapsed = Duration::ZERO;
        worker.host_age_transition_elapsed = Duration::ZERO;
        worker.birth_elapsed = Duration::ZERO;
        worker.immunodeficiency_elapsed = Duration::ZERO;
        worker.travel_elapsed = Duration::ZERO;
        worker.hospitalization_elapsed = Duration::ZERO;
        worker.acquisition_elapsed = Duration::ZERO;
        worker.acquisition_infection_generation_elapsed = Duration::ZERO;
        worker.acquisition_microbiome_generation_elapsed = Duration::ZERO;
        worker.acquisition_microbiome_evaluation_elapsed = Duration::ZERO;
        worker.acquisition_genotype_activation_elapsed = Duration::ZERO;
        worker.acquisition_pair_commit_elapsed = Duration::ZERO;
        worker.acquisition_infection_application_elapsed = Duration::ZERO;
        worker.profile_exchange_elapsed = Duration::ZERO;
        worker.publish_barrier_elapsed = Duration::ZERO;
        worker.commit_barrier_elapsed = Duration::ZERO;
        worker.exchange_barrier_elapsed = Duration::ZERO;
        worker.calibration_elapsed = Duration::ZERO;
        worker.elapsed = Duration::ZERO;
        worker.affinity.observed_cpu = None;
    }
    format!("{report:?}")
}

#[test]
fn terminal_resistance_wheel_keeps_owner_updates_and_clearance_wakeups() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    insert_route_test_microbiome(&mut shard, &program, 0, 0, 0);
    shard.microbiome_resistance_wheel.set_final_day(256);
    shard.schedule_microbiome_clearance(0, 0, 257, 255);
    shard.schedule_microbiome_resistance(0, 0, 257, 255);
    shard.microbiome_resistance_wheel.assert_pristine();
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    assert_eq!(shard.microbiomes.reversion_due(0, 0), 257);
    #[cfg(feature = "v3-versioned-pair-events")]
    assert_eq!(shard.microbiomes.resistance_version(0, 0), 1);
    let mut due = Vec::new();
    shard.microbiome_clearance_wheel.take_due(257, &mut due);
    assert_eq!(due.len(), 1);
    assert_eq!(microbiome_due_pair(due[0]), 0);
}

#[test]
fn terminal_workers_preserve_state_and_both_exports() {
    use crate::engine_v3::full_output::{V3FullOutputArtifact, V3FullOutputIdentity};
    use std::io::{self, Cursor, Write};
    use std::sync::{Arc, Mutex};

    #[derive(Clone, Default)]
    struct Regional(Arc<Mutex<Vec<u8>>>);

    impl Write for Regional {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(bytes);
            Ok(bytes.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    const RUN_ID: u32 = 42;
    let run = GenotypeEpochRunConfig {
        passes: 7,
        calibration_collect_stride: 1,
        ..multi_worker_run_config(253)
    };
    let execute = |terminal: bool| {
        let mut runtime = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
            matched_baseline_runtime_config(2_048, 2, run.seed),
            crate::config::matched_baseline_inputs(),
        );
        let bytes = Regional::default();
        runtime
            .regional_resistance_exchange
            .enable_writer(bytes.clone(), RUN_ID);
        let (report, regional) = if terminal {
            let (report, mut finished) = runtime.run_terminal_observed(run, None);
            (report, finished.finish_regional_resistance_output())
        } else {
            let report = runtime.run(run);
            (report, runtime.finish_regional_resistance_output())
        };
        let regional = regional.unwrap().expect("regional output");
        let bytes = Arc::try_unwrap(bytes.0).unwrap().into_inner().unwrap();
        let mut full = Vec::new();
        V3FullOutputArtifact::new(
            V3FullOutputIdentity::baseline(RUN_ID).unwrap(),
            (&report).into(),
        )
        .unwrap()
        .write_compatible_csv(&mut full, Cursor::new(&bytes), &regional)
        .unwrap();
        (report, bytes, full)
    };
    let (expected, expected_regional, expected_full) = execute(false);
    let (actual, actual_regional, actual_full) = execute(true);
    assert_eq!(actual.workers.len(), 2);
    assert_eq!(actual.completed_passes, run.passes);
    assert_eq!(actual.workers.len(), expected.workers.len());
    // The last worker at the barrier carries the global XOR contribution.
    // Compare the aggregate and each worker's actual state independently.
    assert_eq!(actual.checksum, expected.checksum);
    for (a, b) in actual.workers.iter().zip(&expected.workers) {
        assert_eq!(a.worker_id, b.worker_id);
        assert_eq!(a.schema6_model_state_sha256, b.schema6_model_state_sha256);
    }
    assert!(!actual_regional.is_empty() && actual_regional == expected_regional);
    assert!(!actual_full.is_empty() && actual_full == expected_full);
}

#[test]
fn terminal_run_matches_resumable_reports_across_a_continuation() {
    // A single worker keeps the global checksum on the same worker in both reports.
    const PEOPLE: usize = 512;
    let config = route_test_config(PEOPLE);
    let first = GenotypeEpochRunConfig {
        passes: 0, // Normalized to one pass before computing the terminal day.
        ..multi_worker_run_config(255)
    };

    // Inspect the actual calendars on identical shards. End the continuation on
    // the first pending wakeup so equality cannot rely on an idle interval.
    let day = GenotypeEpochRunConfig { passes: 1, ..first };
    let (mut reference, _) = route_test_shard(PEOPLE);
    let (mut stopped, _) = route_test_shard(PEOPLE);
    stopped.microbiome_resistance_wheel.set_final_day(255);
    let opening = reference.run(day);
    assert_eq!(
        opening.schema6_model_state_sha256,
        stopped.run(day).schema6_model_state_sha256
    );
    stopped.microbiome_resistance_wheel.assert_pristine();
    let wheel = &reference.microbiome_resistance_wheel;
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let pending = wheel.projected_entries_for_test();
    #[cfg(feature = "v3-versioned-pair-events")]
    let pending = wheel.projected_entries_for_test(256);
    let (pair, next, ..) = pending
        .into_iter()
        .min_by_key(|entry| entry.1)
        .expect("a resumable batch must retain future wakeups");
    let passes = (next - 255) as usize;
    assert!(
        (1..=365).contains(&passes),
        "unexpected fixture delay {passes}"
    );
    let last = GenotypeEpochRunConfig {
        passes,
        ..multi_worker_run_config(256)
    };
    let resumed = reference.run(last);
    assert!(reference
        .microbiome_resistance_due_pairs
        .iter()
        .any(|&event| microbiome_due_pair(event) == pair));

    let mut control = GenotypeEpochRuntime::new(config.clone());
    let mut observed = GenotypeEpochRuntime::new(config.clone());
    let expected = normalized_report_projection(control.run(first));
    let (one_day, finished) = GenotypeEpochRuntime::new(config).run_terminal_observed(first, None);
    assert_eq!(expected, normalized_report_projection(one_day));
    drop(finished);
    assert_eq!(
        expected,
        normalized_report_projection(observed.run_observed(first, None))
    );

    let last = GenotypeEpochRunConfig {
        calibration_collect_stride: last.passes,
        ..last
    };
    let expected = control.run(last);
    let (actual, mut finished) = observed.run_terminal_observed(last, None);
    assert_eq!(
        resumed.schema6_model_state_sha256,
        actual.workers[0].schema6_model_state_sha256
    );
    assert_eq!(
        normalized_report_projection(expected),
        normalized_report_projection(actual)
    );
    assert!(finished
        .finish_regional_resistance_output()
        .unwrap()
        .is_none());
    assert!(finished.finish_scoped_death_output().unwrap().is_none());
}

#[cfg(feature = "v3-b17-mode-observer")]
#[test]
fn b17_observer_does_not_mutate_rng_or_model_state() {
    let config = route_test_config(64);
    let run = GenotypeEpochRunConfig {
        passes: 2,
        epoch_start: 0,
        seed: 0xB170_5EED_5A7E_0001,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 128,
    };
    let mut control = GenotypeEpochRuntime::new(config.clone());
    let control_report = control.run(run);
    let mut observed = GenotypeEpochRuntime::new(config);
    observed.enable_b17_mode_observer();
    let observed_report = observed.run(run);

    assert!(control_report.b17_mode_observer.is_none());
    assert!(observed_report.b17_mode_observer.is_some());
    assert_eq!(control_report.checksum, observed_report.checksum);
    assert_eq!(control_report.alive_people, observed_report.alive_people);
    assert_eq!(control_report.unborn_people, observed_report.unborn_people);
    assert_eq!(control_report.deaths_total, observed_report.deaths_total);
    assert_eq!(
        normalized_b17_observer_report_projection(control_report),
        normalized_b17_observer_report_projection(observed_report),
        "observer enablement changes no deterministic report, model, or RNG field"
    );
}

#[test]
fn canonical_acquisition_snapshot_waits_for_stable_bounds_and_preserves_fallback() {
    let (mut shard, _) = route_test_shard(1_024);
    shard.acquisition_canonical_group_snapshot = true;
    shard.acquisition_decomposition = true;
    shard.acquisition_native_traversal_avx512 = true;
    shard.acquisition_quad_traversal_avx512 = true;
    shard.acquisition_native_postprocess_avx512 = true;
    shard.microbiome_clearance = true;
    shard.acquisition_clearance_lower_bound = true;

    assert!(!shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    for timestep in [0_u64, 5_477, 5_478, 7_299] {
        let seed = 0xA17E_5EED ^ timestep.rotate_left(17);
        let mut expected_events = Vec::new();
        let expected_report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            timestep,
            seed,
            &mut expected_events,
        );

        shard.activate_canonical_acquisition_snapshot_if_supported(timestep);
        assert!(
            !shard
                .acquisition_population
                .canonical_microbiome_groups_enabled(),
            "changing pre-7300 sanitation epoch {timestep} must retain fallback membership"
        );

        let mut actual_events = Vec::new();
        let actual_report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            timestep,
            seed,
            &mut actual_events,
        );
        assert_eq!(actual_report, expected_report);
        assert_eq!(actual_events, expected_events);
        assert!(
            actual_report.groups_visited > 0,
            "pre-7300 fallback must visit live acquisition groups"
        );
    }

    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(7_299, 0xA17E_5EED);
    assert!(
        report.microbiome.groups_visited > 0,
        "the production apply path must retain pre-7300 carriage generation"
    );
    assert!(!shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());

    shard.activate_canonical_acquisition_snapshot_if_supported(7_300);
    assert!(shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    // Repeated preparation after the one-way transition is idempotent.
    shard.activate_canonical_acquisition_snapshot_if_supported(7_300);
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[test]
fn canonical_acquisition_snapshot_transitions_through_production_apply_at_day_7300() {
    if !cross_group_geometric_avx512_available() {
        return;
    }

    let (mut shard, _) = route_test_shard(1_024);
    shard.acquisition_canonical_group_snapshot = true;
    shard.acquisition_decomposition = true;
    shard.acquisition_native_traversal_avx512 = true;
    shard.acquisition_quad_traversal_avx512 = true;
    shard.acquisition_native_postprocess_avx512 = true;
    shard.microbiome_clearance = true;
    shard.acquisition_clearance_lower_bound = true;
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();

    let report = shard.apply_acquisition_events(7_300, 0xA17E_5EED);
    assert!(shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    assert!(
        report.microbiome.groups_visited > 0,
        "the first canonical production day must visit live acquisition groups"
    );
}

#[test]
fn canonical_acquisition_snapshot_retains_fallback_when_native_route_is_disabled() {
    let (mut shard, _) = route_test_shard(256);
    shard.acquisition_canonical_group_snapshot = true;
    let disabled_routes = [
        "decomposition",
        "native traversal",
        "quad traversal",
        "native postprocess",
        "microbiome clearance",
        "clearance lower bound",
    ];
    for (disabled, name) in disabled_routes.into_iter().enumerate() {
        shard.acquisition_decomposition = true;
        shard.acquisition_native_traversal_avx512 = true;
        shard.acquisition_quad_traversal_avx512 = true;
        shard.acquisition_native_postprocess_avx512 = true;
        shard.microbiome_clearance = true;
        shard.acquisition_clearance_lower_bound = true;
        match disabled {
            0 => shard.acquisition_decomposition = false,
            1 => shard.acquisition_native_traversal_avx512 = false,
            2 => shard.acquisition_quad_traversal_avx512 = false,
            3 => shard.acquisition_native_postprocess_avx512 = false,
            4 => shard.microbiome_clearance = false,
            5 => shard.acquisition_clearance_lower_bound = false,
            _ => unreachable!(),
        }

        shard.activate_canonical_acquisition_snapshot_if_supported(25_550);
        assert!(
            !shard
                .acquisition_population
                .canonical_microbiome_groups_enabled(),
            "disabled {name} route must not discard fallback membership"
        );

        let mut events = Vec::new();
        let report = shard.acquisition_population.generate_microbiome_events(
            &shard.acquisition_program,
            &shard.acquisition_envelopes,
            25_550,
            0xA17E_5EED,
            &mut events,
        );
        assert!(
            report.groups_visited > 0,
            "disabled {name} route must retain usable scalar membership"
        );
    }
}

/// One occupied pair exactly as the store holds it: identity, payload, and
/// the stored clearance due plus the resistance schedule's due and context.
#[cfg(not(feature = "v3-versioned-pair-events"))]
#[derive(Debug, PartialEq)]
struct OccupiedPairProjection {
    person: usize,
    bacteria: usize,
    mask: u64,
    profile: u32,
    acquired_day: u32,
    clearance_due: u32,
    resistance_due: u32,
    resistance_context: u32,
}

/// Everything a new-pair commit can leave behind, with nothing normalized
/// away that the model can later observe: both timing wheels are captured in
/// level, bucket and INSERTION order, because that order is the order in which
/// later days process due pairs.
#[cfg(not(feature = "v3-versioned-pair-events"))]
#[derive(Debug, PartialEq)]
struct NewPairCommitProjection {
    /// Every occupied pair, in `(person, bacteria)` order.
    records: Vec<OccupiedPairProjection>,
    occupancy: Vec<u64>,
    store_len: usize,
    clearance_wheel: Vec<(u32, u32)>,
    resistance_wheel: Vec<(u32, u32)>,
    new_pairs: Vec<u32>,
    presence: Vec<bool>,
    episode: Vec<bool>,
    presence_counts: Vec<u64>,
    /// `(bacterium, mechanism, frontier length, members)` per indexed donor plane.
    donor_union: Vec<(usize, usize, usize, Vec<u32>)>,
    route: MicrobiomeRouteProjection,
    generation: (AcquisitionGenerationReport, AcquisitionGenerationReport),
    counters: [u64; 7],
    retained_b16: Option<u64>,
}

#[cfg(not(feature = "v3-versioned-pair-events"))]
fn capture_new_pair_commit_projection(
    shard: &GenotypeShard,
    program: &V3ScientificProgram,
    report: &AcquisitionApplyReport,
    day: u64,
    collect: bool,
) -> NewPairCommitProjection {
    let bacteria_count = program.bacteria_count();
    let mut records = Vec::new();
    let mut presence = Vec::with_capacity(bacteria_count * shard.people);
    let mut episode = Vec::with_capacity(bacteria_count * shard.people);
    for person in 0..shard.people {
        for bacteria in 0..bacteria_count {
            if shard.microbiomes.contains(person, bacteria) {
                records.push(OccupiedPairProjection {
                    person,
                    bacteria,
                    mask: shard.microbiomes.mask(person, bacteria),
                    profile: shard.microbiomes.profile(person, bacteria).as_u32(),
                    acquired_day: shard.microbiomes.acquired_day(person, bacteria),
                    clearance_due: shard.microbiomes.clearance_due(person, bacteria),
                    resistance_due: shard.microbiomes.reversion_due(person, bacteria),
                    resistance_context: shard.microbiomes.resistance_schedule(person, bacteria).1,
                });
            }
            presence.push(
                shard
                    .acquisition_population
                    .has_microbiome(bacteria, person),
            );
            episode.push(shard.acquisition_population.is_infected(bacteria, person));
        }
    }
    let index = shard
        .hgt_donor_index
        .as_ref()
        .expect("the route-test shard owns a production donor index");
    let mut donor_union = Vec::new();
    for bacteria in 0..bacteria_count {
        for mechanism in 0..program.mechanism_count() {
            if index.plane_of(bacteria, mechanism).is_none() {
                continue;
            }
            let members = (0..shard.people)
                .filter(|&person| index.has_mechanism(person, bacteria, mechanism))
                .map(|person| person as u32)
                .collect();
            donor_union.push((
                bacteria,
                mechanism,
                index.frontier_len(bacteria, mechanism),
                members,
            ));
        }
    }
    NewPairCommitProjection {
        records,
        occupancy: shard.microbiomes.bacteria_masks().to_vec(),
        store_len: shard.microbiomes.len(),
        clearance_wheel: shard
            .microbiome_clearance_wheel
            .projected_entries_for_test(),
        resistance_wheel: shard
            .microbiome_resistance_wheel
            .projected_entries_for_test(),
        new_pairs: shard.microbiome_new_pairs.clone(),
        presence,
        episode,
        presence_counts: shard.acquisition_population.microbiome_counts().collect(),
        donor_union,
        route: capture_microbiome_route_projection(shard, 0, 0, day),
        generation: (report.microbiome.clone(), report.infection.clone()),
        counters: [
            report.microbiome_treated_events,
            report.treated_baseline_clearances,
            report.same_day_microbiome_clearances,
            report.same_day_treated_microbiome_clearances,
            report.checksum,
            report.local_persistence_sample_hits_carriage,
            report.local_persistence_incorporations_carriage,
        ],
        retained_b16: collect.then(|| {
            shard
                .daily_summary
                .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage)
        }),
    }
}

// The resolved new-pair commit transaction against the addressed commit it
// stands in for. Both legs apply the same generated acquisition day: real
// events, real profile sampling against a planted archive, real same-day
// clearance and real infection application. The direct leg takes the
// resolved transaction wherever it is eligible; the deferred leg commits the
// same pairs in the same order through the addressed commit. Every kind of
// new pair that day produces is therefore committed by both. The complete
// carriage state must agree, and the wheels must agree in insertion order,
// for retained and unretained output. The queued new-pair route is not
// eligible: there the direct leg must leave the addressed commit's queue.
#[cfg(not(feature = "v3-versioned-pair-events"))]
#[test]
fn resolved_pair_commit_matches_the_addressed_commit_on_a_generated_day() {
    const PEOPLE: usize = 4_096;
    const DAY: u64 = 25_550;
    const SEED: u64 = 0x5EED_C0DE_0B5E_55ED;

    // One leg: `(projection, new pairs, new pairs with a nonzero mask)`.
    let run = |direct: bool, fused: bool, collect: bool| {
        let _new_pair_route = if fused {
            FusedRouteOverrideGuard::fused()
        } else {
            FusedRouteOverrideGuard::non_fused()
        };
        let (mut shard, program) =
            route_test_shard_with_local_persistence(PEOPLE, FORCED_PERSISTENCE_PARAMS);
        shard.acquisition_events = true;
        shard.acquisition_direct_microbiome_commit_override_for_test = Some(direct);
        // The resolved transaction stands in for the commit that does not
        // poll carrier flags; pin that commit on both legs.
        shard.deferred_carrier_reconciliation = true;
        plant_persistence_archive_grid(&mut shard, &program);
        shard.treatments.rebuild_activity_snapshot();
        shard.daily_summary.begin_day(collect);
        shard
            .daily_summary
            .prepare_current_drug_people(shard.treatments.current_people());
        let occupancy_before = shard.microbiomes.bacteria_masks().to_vec();

        let report = shard.apply_acquisition_events(DAY, SEED);

        let mut new_pairs = 0usize;
        let mut new_resistant_pairs = 0usize;
        for (person, (&after, &before)) in shard
            .microbiomes
            .bacteria_masks()
            .iter()
            .zip(&occupancy_before)
            .enumerate()
        {
            let mut acquired = after & !before;
            while acquired != 0 {
                let bacteria = acquired.trailing_zeros() as usize;
                acquired &= acquired - 1;
                new_pairs += 1;
                new_resistant_pairs += usize::from(shard.microbiomes.mask(person, bacteria) != 0);
            }
        }
        (
            capture_new_pair_commit_projection(&shard, &program, &report, DAY, collect),
            new_pairs,
            new_resistant_pairs,
        )
    };

    for collect in [false, true] {
        for fused in [true, false] {
            let case = format!("fused={fused} collect={collect}");
            let (addressed, addressed_new, addressed_resistant) = run(false, fused, collect);
            let (resolved, resolved_new, resolved_resistant) = run(true, fused, collect);

            // The day must actually commit new pairs, including pairs whose
            // sampled mask is nonzero (the HGT-union and resistance-schedule
            // side of the transaction), or the comparison below would hold
            // vacuously.
            assert!(
                resolved.generation.0.events > 0,
                "{case}: no carriage event"
            );
            assert!(resolved_new > 0, "{case}: no new carriage pair committed");
            assert!(
                resolved_resistant > 0,
                "{case}: no new pair carried a sampled nonzero mask"
            );
            assert_eq!(
                (resolved_new, resolved_resistant),
                (addressed_new, addressed_resistant),
                "{case}"
            );
            assert_eq!(
                resolved.new_pairs.is_empty(),
                fused,
                "{case}: only the queued route defers new pairs"
            );

            assert_eq!(resolved.records, addressed.records, "{case}: records");
            assert_eq!(resolved.occupancy, addressed.occupancy, "{case}: occupancy");
            assert_eq!(
                resolved.clearance_wheel, addressed.clearance_wheel,
                "{case}: clearance wheel insertion order"
            );
            assert_eq!(
                resolved.resistance_wheel, addressed.resistance_wheel,
                "{case}: resistance wheel insertion order"
            );
            assert_eq!(resolved.new_pairs, addressed.new_pairs, "{case}: queue");
            assert_eq!(resolved.presence, addressed.presence, "{case}: presence");
            assert_eq!(
                resolved.presence_counts, addressed.presence_counts,
                "{case}: presence counts"
            );
            assert_eq!(
                resolved.donor_union, addressed.donor_union,
                "{case}: donor union"
            );
            assert_eq!(resolved.counters, addressed.counters, "{case}: report");
            assert_eq!(resolved, addressed, "{case}");
        }
    }
}
