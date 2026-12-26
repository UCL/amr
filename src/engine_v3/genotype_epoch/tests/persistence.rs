use super::*;

// The regional update runs during exchange and publication only when
// `epoch % 365 == 0`. Acquisitions first see it in the following epoch.
// Select every exchange mode explicitly to avoid environment defaults.
// Require a nonzero ratchet state on each route before comparison so
// identical empty results cannot pass.
#[test]
fn regional_ratchet_updates_only_on_the_annual_epoch_boundary() {
    let build_config = || GenotypeEpochRuntimeConfig {
        // Fresh-start parity removes the former constructor/day-0 double
        // count. Keep enough real pre-rule observations for at least one
        // region × bacterium community slot to cross the official
        // 100-profile ratchet evidence threshold on the first publish.
        people: 16_384,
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
    };
    let run_config = |epoch_start| GenotypeEpochRunConfig {
        passes: 1,
        epoch_start,
        seed: 0x64D9_21A5_FC65_F6C1,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let modes = [
        (
            "synchronous",
            ExchangeModeOverride {
                lookahead: false,
                partitioned_summary: true,
                ratchet_writer_moved_for_test: false,
            },
        ),
        (
            "partitioned-pipelined",
            ExchangeModeOverride {
                lookahead: true,
                partitioned_summary: true,
                ratchet_writer_moved_for_test: false,
            },
        ),
        (
            "non-partitioned-pipelined",
            ExchangeModeOverride {
                lookahead: true,
                partitioned_summary: false,
                ratchet_writer_moved_for_test: false,
            },
        ),
    ];
    let mut baseline: Option<(u64, Vec<u64>)> = None;
    for (name, mode) in modes {
        let mut runtime =
            GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(), mode);
        let exchange = Arc::clone(&runtime.profile_exchange);
        // SAFETY: construction has returned after every worker reported
        // ready. The workers exist but are idle at their command receivers.
        // No run has been dispatched, so no exchange phase or boundary call
        // can be in flight.
        let initial_fingerprint = unsafe { exchange.regional_ratchet_fingerprint() };
        runtime.run(run_config(0));
        // SAFETY: `run()` returned with every worker reply received and
        // the persistent workers idle (workers join only in Drop); no
        // phase or reader is in flight anywhere.
        let annual_fingerprint = unsafe { exchange.regional_ratchet_fingerprint() };
        assert_ne!(
            annual_fingerprint, initial_fingerprint,
            "{name}: epoch 0 is an annual boundary — the ratchet must update from the published profiles"
        );
        // SAFETY: same quiescent-witness contract.
        let annual_snapshot = unsafe { exchange.regional_ratchet_snapshot() };
        assert!(
            annual_snapshot.iter().any(|value| *value > 0.0),
            "{name}: the annual update must produce NONZERO ratchet state before any comparison"
        );
        let annual_bits: Vec<u64> = annual_snapshot.iter().map(|v| v.to_bits()).collect();
        if let Some((expected_fingerprint, expected_bits)) = &baseline {
            assert_eq!(
                &annual_fingerprint, expected_fingerprint,
                "{name}: the annual writer publishes the identical ratchet fingerprint"
            );
            assert_eq!(
                &annual_bits, expected_bits,
                "{name}: the annual writer publishes bit-identical ratchet state"
            );
        } else {
            baseline = Some((annual_fingerprint, annual_bits));
        }
        runtime.run(run_config(1));
        // SAFETY: `run()` returned with every worker reply received and
        // the persistent workers idle (workers join only in Drop).
        assert_eq!(
            unsafe { exchange.regional_ratchet_fingerprint() },
            annual_fingerprint,
            "{name}: a non-annual epoch must leave the ratchet state untouched"
        );
    }
}

// Run actual epochs and compare the exchange's cfg(test) clock marks
// for acquisition completion and entry to the annual ratchet writer.
// A prior lookahead exchange completes before acquisition. The current
// writer must follow acquisition in the same epoch. As a control, move
// the writer before acquisition and skip its commit-point call. This
// must invert the marks so the test can detect a misplaced writer.
#[test]
fn ratchet_writer_runs_after_same_epoch_acquisition() {
    let build_config = |worker_count| GenotypeEpochRuntimeConfig {
        // Non-vacuous under fresh-start semantics: one real pre-rule
        // publication, without constructor duplication, must cross the
        // official 100-profile regional evidence threshold.
        people: 16_384,
        worker_count,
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
        epoch_start: 0,
        seed: 0x64D9_21A5_FC65_F6C1,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    // Control: the unmodified production path in ordinary and pipelined
    // modes, two workers each.
    for (name, mode) in [
        (
            "ordinary",
            ExchangeModeOverride {
                lookahead: false,
                partitioned_summary: true,
                ratchet_writer_moved_for_test: false,
            },
        ),
        (
            "partitioned-pipelined",
            ExchangeModeOverride {
                lookahead: true,
                partitioned_summary: true,
                ratchet_writer_moved_for_test: false,
            },
        ),
    ] {
        let mut runtime =
            GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(2), mode);
        let exchange = Arc::clone(&runtime.profile_exchange);
        runtime.run(run_config());
        let (acquisition_mark, writer_mark) = exchange.test_order_marks();
        assert!(
            acquisition_mark > 0,
            "{name}: the acquisition stage is marked"
        );
        assert!(writer_mark > 0, "{name}: the annual writer is marked");
        assert!(
            writer_mark > acquisition_mark,
            "{name}: the annual ratchet writer runs strictly after same-epoch acquisition"
        );
        // SAFETY: `run()` returned with every worker reply received and
        // the persistent workers idle (workers join only in Drop).
        let snapshot = unsafe { exchange.regional_ratchet_snapshot() };
        assert!(
            snapshot.iter().any(|value| *value > 0.0),
            "{name}: nonzero ratchet state (the writer actually fired)"
        );
    }
    // Controlled mutation: the writer moved before same-epoch
    // acquisition (single-worker leg, so the early writer has no
    // concurrent reader). The commit-point call is skipped, so the mark
    // order inverts — proving the oracle above is sensitive to writer
    // placement.
    let mut runtime = GenotypeEpochRuntime::new_with_exchange_mode_for_test(
        build_config(1),
        ExchangeModeOverride {
            lookahead: false,
            partitioned_summary: true,
            ratchet_writer_moved_for_test: true,
        },
    );
    let exchange = Arc::clone(&runtime.profile_exchange);
    runtime.run(run_config());
    let (acquisition_mark, writer_mark) = exchange.test_order_marks();
    assert!(acquisition_mark > 0 && writer_mark > 0);
    assert!(
        writer_mark < acquisition_mark,
        "mutation: the moved writer fires before same-epoch acquisition, inverting the oracle"
    );
}

// Check byte-identical replay of the complete regional ratchet state
// on one fixed two-worker partition. Fresh candidates can depend on
// worker assignment, so this comparison establishes no equivalence
// across worker counts.
#[test]
fn regional_ratchet_replay_is_deterministic_across_two_workers() {
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 4_096,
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
    };
    let run_config = || GenotypeEpochRunConfig {
        passes: 2,
        epoch_start: 0,
        seed: 0x64D9_21A5_FC65_F6C1,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let mut first_runtime = GenotypeEpochRuntime::new(build_config());
    let first_exchange = Arc::clone(&first_runtime.profile_exchange);
    let first_report = first_runtime.run(run_config());
    let mut second_runtime = GenotypeEpochRuntime::new(build_config());
    let second_exchange = Arc::clone(&second_runtime.profile_exchange);
    let second_report = second_runtime.run(run_config());
    assert_eq!(
        unsafe {
            // SAFETY: both `run()` calls returned with every reply received and the
            // persistent workers idle (workers join only in Drop);
            // no phase or reader is in flight anywhere.
            first_exchange.regional_ratchet_fingerprint()
        },
        unsafe {
            // SAFETY: same quiescent-witness contract.
            second_exchange.regional_ratchet_fingerprint()
        },
        "the complete regional ratchet state replays byte-identically"
    );
    // Compare the complete snapshots in order as well as their fingerprints.
    // Use `to_bits()` for each element because `+0.0 == -0.0` under ordinary
    // `f64` equality and replay requires identical bits.
    let first_snapshot = unsafe {
        // SAFETY: same quiescent-witness contract.
        first_exchange.regional_ratchet_snapshot()
    };
    let second_snapshot = unsafe {
        // SAFETY: same quiescent-witness contract.
        second_exchange.regional_ratchet_snapshot()
    };
    let first_bits: Vec<u64> = first_snapshot.iter().map(|v| v.to_bits()).collect();
    let second_bits: Vec<u64> = second_snapshot.iter().map(|v| v.to_bits()).collect();
    assert_eq!(
        first_bits, second_bits,
        "the complete regional ratchet snapshot bit patterns replay exactly"
    );
    assert_eq!(first_report.checksum, second_report.checksum);
    assert!(
        first_report.profile_reservoir_profiles > 0,
        "the fixture must exercise the reservoir"
    );
}

// At scalar microbiome import, filter the sampled profile for host
// eligibility even if an older or foreign reservoir still contains an
// ineligible bit.
#[test]
fn scalar_microbiome_import_drops_host_ineligible_reservoir_bits() {
    let people = 8usize;
    let (shard, program) = route_test_shard(people);

    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let omp_k35_36 = route_test_mechanism_idx(ResistanceMechanism::PorinLossOmpk35_36);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let invalid_bit = 1u64 << omp_k35_36;
    let eligible_bit = 1u64 << ctx_m;
    let ecoli_host = program.host_eligible_mechanism_mask(escherichia_coli);
    let klebsiella_host = program.host_eligible_mechanism_mask(klebsiella);
    assert_eq!(ecoli_host & invalid_bit, 0);
    assert_ne!(ecoli_host & eligible_bit, 0);
    assert_ne!(klebsiella_host & invalid_bit, 0);
    assert_ne!(klebsiella_host & eligible_bit, 0);

    // Plant single-profile hospital strata for region 0 so sampling is
    // deterministic; the planted masks deliberately carry the invalid bit.
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xC0FF_EE00_D15E_A5E5,
        retention_key: 0xC0FF_EE00_D15E_A5E5,
    };
    // SAFETY: this test thread is the unique logical owner of worker 0
    // for this fixture exchange phase; the single thread sequences the
    // whole phase, so no concurrent phase exists for the fixture's
    // lifetime.
    unsafe {
        shard.profile_exchange.synchronize_worker(
            0,
            [
                ProfileObservation {
                    region: 0,
                    bacteria: escherichia_coli as u8,
                    hospital: true,
                    mask: invalid_bit | eligible_bit,
                },
                ProfileObservation {
                    region: 0,
                    bacteria: klebsiella as u8,
                    hospital: true,
                    mask: invalid_bit | eligible_bit,
                },
            ],
            1.0,
            1.0,
            phase,
        );
    }

    // Hospital acquisitions inherit with probability 1.0, so the apply
    // path always samples the planted profile.
    let context = AcquisitionPersonContext::new(0, 0, true);
    let event =
        AcquisitionEvent::new_for_test(0, escherichia_coli as u8, context, 0x1234_5678_9ABC_DEF0);
    let (applied, applied_from_local_persistence) =
        shard.sample_microbiome_acquisition_mask(event, context);
    assert_eq!(
        applied, eligible_bit,
        "scalar microbiome import must drop the host-ineligible bit and keep the eligible bit"
    );
    assert!(
        !applied_from_local_persistence,
        "persistence-disabled fixture must report no persistence provenance"
    );

    // Positive control: a bacterium that hosts both mechanisms keeps both.
    let control_event =
        AcquisitionEvent::new_for_test(0, klebsiella as u8, context, 0x1234_5678_9ABC_DEF0);
    let (control, _) = shard.sample_microbiome_acquisition_mask(control_event, context);
    assert_eq!(control, invalid_bit | eligible_bit);
}

/// Publish a mixed mask directly into the test archive. Force a
/// persistence sample and check that acquisition keeps only the
/// eligible bit. The separate prevention tests check the incoming
/// mask against the 0.5 activity threshold.
// Observation history may contain host-ineligible or unknown bits.
// The acquisition boundary must filter a persistence sample just as
// it filters an active-reservoir sample.
#[test]
fn local_persistence_history_cannot_reintroduce_host_ineligible_bits() {
    let (shard, program) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let omp_k35_36 = route_test_mechanism_idx(ResistanceMechanism::PorinLossOmpk35_36);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let invalid_bit = 1u64 << omp_k35_36;
    let eligible_bit = 1u64 << ctx_m;
    assert_eq!(
        program.host_eligible_mechanism_mask(escherichia_coli) & invalid_bit,
        0
    );
    assert_ne!(
        program.host_eligible_mechanism_mask(escherichia_coli) & eligible_bit,
        0
    );
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0x1057_5EED_00D1_5EA5,
        retention_key: 0x1057_5EED_00D1_5EA5,
    };
    // SAFETY: this test thread is the unique logical owner of worker 0
    // for this fixture exchange phase; the single thread sequences the
    // whole phase, so no concurrent phase exists for the fixture's
    // lifetime.
    unsafe {
        shard.profile_exchange.synchronize_worker(
            0,
            [ProfileObservation {
                region: 0,
                bacteria: escherichia_coli as u8,
                hospital: false,
                mask: invalid_bit | eligible_bit,
            }],
            1.0,
            1.0,
            phase,
        );
    }
    let context = AcquisitionPersonContext::new(0, 0, false);
    let stream = (0u64..4_096)
        .find(|&stream| {
            let gate = splitmix64(stream ^ 0xA409_3822_299F_31D0);
            unit_f64(gate)
                < shard
                    .acquisition_program
                    .microbiome_profile_inheritance_probability(escherichia_coli, false, 1.0)
        })
        .expect("an inheritance-passing stream must exist");
    let event = AcquisitionEvent::new_for_test(0, escherichia_coli as u8, context, stream);
    let (mask, from_local_persistence) = shard.sample_microbiome_acquisition_mask(event, context);
    assert!(
        from_local_persistence,
        "the forced gate must draw from the planted archive"
    );
    assert_eq!(
        mask, eligible_bit,
        "the acquisition boundary strips the host-ineligible bit from the persistence sample"
    );
}

// Fix the event and draw to avoid searching seeds or days. Applying
// one forced carriage acquisition must incorporate one persistence
// sample, increment the carriage counter once and leave the infection
// counter unchanged.
#[test]
fn local_persistence_carriage_incorporation_counts_exactly_once() {
    let (mut shard, program) =
        route_test_shard_with_local_persistence(8, FORCED_PERSISTENCE_PARAMS);
    shard.acquisition_events = true;
    plant_persistence_archive_grid(&mut shard, &program);
    shard.treatments.rebuild_activity_snapshot();
    let timestep = 25_550u64;
    let seed = 0xA17E_5EEDu64;
    let acquired_day = timestep as u32;
    let clearance_unit = |person: usize, bacteria: usize| {
        unit_f64(splitmix64(
            seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (shard.global_start as u64 + person as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x3C6E_F372_FE94_F82B,
        ))
    };
    let (person, bacteria, context) = (0..shard.people)
        .flat_map(|person| {
            (0..program.bacteria_count()).map(move |bacteria| (person, bacteria))
        })
        .filter_map(|(person, bacteria)| {
            if shard.microbiomes.contains(person, bacteria)
                || program.host_eligible_mechanism_mask(bacteria) == 0
                || !shard.treatments.activity_exposures_for_person(person).is_empty()
            {
                return None;
            }
            let context = shard.acquisition_population.context(person);
            let inheritance = shard
                .acquisition_program
                .microbiome_profile_inheritance_probability(bacteria, context.in_hospital, 1.0);
            let baseline = shard
                .microbiome_clearance_program
                .probability(bacteria, acquired_day, timestep);
            // The same-day clearance draw is stream-independent, so
            // survival must be a property of the (person, bacterium)
            // identity itself.
            (inheritance > 0.0 && clearance_unit(person, bacteria) >= baseline)
                .then_some((person, bacteria, context))
        })
        .next()
        .expect("an untreated non-carrier pair with positive inheritance and surviving clearance identity");
    let inheritance_probability = shard
        .acquisition_program
        .microbiome_profile_inheritance_probability(bacteria, context.in_hospital, 1.0);
    let baseline_applies = shard.acquisition_clearance_lower_bound;
    assert!(baseline_applies);
    let stream = (0u64..4_096)
        .find(|&stream| {
            unit_f64(splitmix64(stream ^ 0xA409_3822_299F_31D0)) < inheritance_probability
        })
        .expect("an inheritance-passing stream must exist");
    shard.forced_microbiome_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    shard.forced_infection_events_for_test = Vec::new();
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(timestep, seed);
    assert_eq!(report.microbiome.events, 1, "exactly one forced event");
    assert_eq!(
        report.infection.events, 0,
        "forced mode suppresses infection generation"
    );
    assert_eq!(
        report.local_persistence_incorporations_carriage, 1,
        "one carriage incorporation"
    );
    assert_eq!(
        report.local_persistence_incorporations_infection, 0,
        "never the infection counter"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        1,
        "the retained-row B16 carriage source follows the v1 pre-clearance observation"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsInfection),
        0,
        "the retained-row B16 infection source stays disjoint"
    );
}

// A forced infection acquisition incorporates one persistence sample.
// Only the infection counter should advance, exactly once. Fix the
// event and draw so the test needs no search across seeds or days.
#[test]
fn local_persistence_infection_incorporation_counts_exactly_once() {
    let (mut shard, program) =
        route_test_shard_with_local_persistence(8, FORCED_PERSISTENCE_PARAMS);
    shard.acquisition_events = true;
    plant_persistence_archive_grid(&mut shard, &program);
    shard.treatments.rebuild_activity_snapshot();
    let (person, bacteria, context) = (0..shard.people)
        .flat_map(|person| (0..program.bacteria_count()).map(move |bacteria| (person, bacteria)))
        .filter_map(|(person, bacteria)| {
            if shard.microbiomes.contains(person, bacteria)
                || shard.acquisition_population.is_infected(bacteria, person)
                || program.host_eligible_mechanism_mask(bacteria) == 0
                || !shard
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
            {
                return None;
            }
            let context = shard.acquisition_population.context(person);
            (shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, context.in_hospital)
                > 0.0)
                .then_some((person, bacteria, context))
        })
        .next()
        .expect(
            "an untreated non-carrier, non-infected pair with positive human-reservoir probability",
        );
    assert!(
        shard
            .treatments
            .activity_exposures_for_person(person)
            .is_empty(),
        "the forced acceptance case needs an untreated person so prevention cannot fire"
    );
    let human_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, context.in_hospital);
    let stream = (0u64..4_096)
        .find(|&stream| unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability)
        .expect("a human-reservoir stream must exist");
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(25_550, 0xA17E_5EED);
    assert_eq!(report.infection.events, 1, "exactly one forced event");
    assert_eq!(
        report.microbiome.events, 0,
        "forced mode suppresses microbiome generation"
    );
    assert_eq!(
        report.local_persistence_incorporations_infection, 1,
        "one infection incorporation"
    );
    assert_eq!(
        report.local_persistence_incorporations_carriage, 0,
        "never the carriage counter"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsInfection),
        1,
        "the retained-row B16 infection source follows the accepted incorporation"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        0,
        "the retained-row B16 carriage source stays disjoint"
    );
}

#[test]
fn custom_initial_level_exact_and_predecessor_start_retained_on_both_routes() {
    let bacteria = 0usize;
    let levels = [INFECTION_EPS, f64::from_bits(INFECTION_EPS.to_bits() - 1)];
    for initial_level in levels {
        // Construction route: constrain SyntheticStress so only
        // bacterium zero visits the one-person shard and infection
        // seeding is certain.
        let program = route_test_program_with_initial_level(bacteria, initial_level);
        let mut config = route_test_config(1);
        config.carriage_stride = 10_007;
        config.infection_stride = 1;
        let (shard, program) =
            route_test_shard_with_program_and_config(program, config, true, true);
        assert_eq!(shard.infections[bacteria].len(), 1);
        let record = shard
            .person_infections
            .find_bacteria(0, bacteria)
            .expect("construction installs one canonical owner")
            .record as usize;
        assert_eq!(
            shard.infections[bacteria].level[record].to_bits(),
            initial_level.to_bits()
        );
        assert!(matches!(
            shard.classify_acquisition_pair(bacteria, 0),
            AcquisitionPairClassification::Lingering {
                record: classified
            } if classified == record
        ));
        assert!(shard.acquisition_population.is_infected(bacteria, 0));
        assert_eq!(shard.active_infections_by_person[0], 1);
        assert_eq!(shard.active_above_eps_infections_by_person[0], 0);
        assert_eq!(shard.active_clinical_infections_by_person[0], 0);
        let profile = shard.infections[bacteria].profile[record];
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, profile),
            (0, 1)
        );
        let tracker_base = bacteria * program.mechanism_count();
        assert!(
            shard.infection_mechanism_tracker.counts()
                [tracker_base..tracker_base + program.mechanism_count()]
                .iter()
                .all(|&count| count == 0),
            "construction never publishes a retained initial profile"
        );
        let (active_context, _, _, _, _, _, _, _) = shard.debug_infection_context_stocks();
        assert_eq!(active_context[bacteria], 0);

        // Fresh acquisition route under the same custom science.
        let program = route_test_program_with_initial_level(bacteria, initial_level);
        let mut config = route_test_config(1);
        config.carriage_stride = 10_007;
        config.infection_stride = 1;
        let (mut shard, program) =
            route_test_shard_with_program_and_config(program, config, true, true);
        reset_route_test_state(
            &mut shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        shard.acquisition_population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false)],
            vec![0.0],
            program.bacteria_count(),
            &shard.acquisition_envelopes,
        );
        shard.acquisition_events = true;
        let context = shard.acquisition_population.context(0);
        let event =
            AcquisitionEvent::new_for_test(0, bacteria as u8, context, 0x24e0_a7a0_b865_909c);
        shard.forced_microbiome_events_for_test = Vec::new();
        shard.forced_infection_events_for_test = vec![event];
        shard.daily_summary.begin_day(true);
        shard.treatments.rebuild_activity_snapshot();
        let day = 25_550u64;
        let report = shard.apply_acquisition_events(day, 0xA17E_5EED);
        assert_eq!(report.infection.events, 1);
        assert_eq!(report.infection_prevented, 0);
        let record = shard
            .person_infections
            .find_bacteria(0, bacteria)
            .expect("fresh acquisition installs one canonical owner")
            .record as usize;
        assert_eq!(shard.infections[bacteria].len(), 1);
        assert_eq!(
            shard.infections[bacteria].level[record].to_bits(),
            initial_level.to_bits()
        );
        assert!(matches!(
            shard.classify_acquisition_pair(bacteria, 0),
            AcquisitionPairClassification::Lingering {
                record: classified
            } if classified == record
        ));
        assert_eq!(shard.active_infections_by_person[0], 1);
        assert_eq!(shard.active_above_eps_infections_by_person[0], 0);
        assert_eq!(shard.active_clinical_infections_by_person[0], 0);
        let profile = shard.infections[bacteria].profile[record];
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, profile),
            (0, 1)
        );
        assert!(
            shard.infection_mechanism_tracker.counts()
                [tracker_base..tracker_base + program.mechanism_count()]
                .iter()
                .all(|&count| count == 0),
            "fresh retained initial profile never enters the active tracker"
        );
        assert_eq!(
            shard
                .post_infection_evaluations
                .scheduled_start_day_and_generation(0, bacteria)
                .map(|(scheduled_day, _)| scheduled_day),
            Some(day as u32)
        );
        shard.daily_summary.finish_distinct_people();
        let log = publish_daily_summary(&mut shard, 1);
        let row = log.row(log.len() - 1).expect("one committed incidence row");
        assert_eq!(row.scalar(DailyScalar::InfectionAcquisitionEvents), 1);
        assert_eq!(row.scalar(DailyScalar::NewlyInfectedCount), 1);
        assert_eq!(
            row.by_bacteria(DailyBacteriaCount::NewlyInfected)[bacteria],
            1
        );
        assert_eq!(
            row.by_bacteria(DailyBacteriaCount::Infections)[bacteria],
            0,
            "retained physical occupancy is not an active S01 infection"
        );
        let context_log = shard.daily_summary_exchange.take_infection_context_log();
        let context_row = context_log
            .row(context_log.len() - 1)
            .expect("one committed context row");
        assert_published_context_matches_oracle(&shard, context_row);
    }
}

#[test]
fn steady_state_replacement_covers_old_and_new_active_retained_matrix() {
    let bacteria = 0usize;
    let active_level = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let retained_level = INFECTION_EPS;
    for (old_active, replacement_active) in
        [(true, true), (true, false), (false, true), (false, false)]
    {
        let replacement_level = if replacement_active {
            active_level
        } else {
            retained_level
        };
        let key = format!("{}_initial_infection_level", BACTERIA_LIST[bacteria]);
        let store = crate::config::reference_inputs_for_test()
            .with_numeric_overrides_for_test(&[(&key, replacement_level)]);
        let mut config = route_test_config(1);
        config.initialization =
            GenotypeEpochInitialization::CurrentDemography { seed: 0xC0DD_E5EED };
        let (mut shard, program) =
            route_test_shard_with_store_and_config(&store, config, true, true);
        reset_route_test_state(
            &mut shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        shard.acquisition_population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::new(0, 0, false)],
            vec![0.0],
            program.bacteria_count(),
            &shard.acquisition_envelopes,
        );
        let mechanism = shard
            .resistance_program
            .hgt_envelope_paths()
            .iter()
            .find_map(|path| {
                let mechanism = path.mechanism as usize;
                (path.donor_bacteria as usize == bacteria
                    && program.host_eligible_mechanism_mask(bacteria) & (1u64 << mechanism) != 0)
                    .then_some(mechanism)
            })
            .expect("matrix fixture needs one indexed host-eligible mechanism");
        enable_production_donor_index(&mut shard, 1, &program);
        let plane = shard
            .hgt_donor_index
            .as_ref()
            .and_then(|index| index.plane_of(bacteria, mechanism))
            .expect("selected pair must have an index plane");
        let mask = 1u64 << mechanism;
        let old_record = push_route_test_infection(&mut shard, &program, 0, bacteria, mask, 0);
        shard.acquisition_population.set_infected(bacteria, 0, true);
        if let Some(index) = shard.hgt_donor_index.as_mut() {
            index.transition_infection(0, bacteria, 0, mask, 0);
        }
        shard.seed_infection_context_stocks();
        shard.immune_clearance = false;
        shard.clinical_progression = false;
        shard.testing = false;
        if !old_active {
            shard.infections[bacteria].level[old_record] = active_level;
            shard.infections[bacteria].baseline_change[old_record] = retained_level - active_level;
            shard.progress_infections(25_550, 0xD1A6_0019);
            assert_eq!(
                shard.infections[bacteria].level[old_record].to_bits(),
                retained_level.to_bits()
            );
            shard.infections[bacteria].baseline_change[old_record] = 0.0;
        }
        assert_eq!(
            shard.infections[bacteria].level[old_record] > INFECTION_EPS,
            old_active
        );
        assert_eq!(
            shard.active_above_eps_infections_by_person[0],
            u8::from(old_active)
        );

        // Infinite clearance log-odds makes the immune-clearance draw
        // certain without changing the old record's threshold class.
        shard.infections[bacteria].clearance_base_log_odds[old_record] = f64::INFINITY;
        shard.immune_clearance = true;
        shard.steady_state_clearance_replacement = true;
        let day = 25_551u64;
        let report = shard.progress_infections(day, 0xC1EA_2A11);
        assert_eq!(report.clearance_candidates, 1);
        assert_eq!(report.immune_clearance_events, 1);
        assert_eq!(shard.infections[bacteria].len(), 1);
        let replacement = shard
            .person_infections
            .find_bacteria(0, bacteria)
            .expect("steady-state replacement installs one owner")
            .record as usize;
        assert_eq!(
            shard.infections[bacteria].level[replacement].to_bits(),
            replacement_level.to_bits()
        );
        let classification = shard.classify_acquisition_pair(bacteria, 0);
        assert!(
            if replacement_active {
                matches!(classification, AcquisitionPairClassification::Active)
            } else {
                matches!(
                    classification,
                    AcquisitionPairClassification::Lingering {
                        record: classified
                    } if classified == replacement
                )
            },
            "replacement classification must match the configured level"
        );
        assert!(shard.acquisition_population.is_infected(bacteria, 0));
        assert_eq!(shard.active_infections_by_person[0], 1);
        assert_eq!(
            shard.active_above_eps_infections_by_person[0],
            u8::from(replacement_active)
        );
        assert_eq!(
            shard.active_clinical_infections_by_person[0],
            u8::from(
                replacement_active && program.included_in_clinical_population_summary(bacteria)
            )
        );
        let profile = shard.infections[bacteria].profile[replacement];
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, profile),
            if replacement_active { (1, 0) } else { (0, 1) }
        );
        assert_eq!(
            shard.infection_mechanism_tracker.counts()
                [bacteria * program.mechanism_count() + mechanism],
            u64::from(replacement_active)
        );
        assert_eq!(
            shard
                .post_infection_evaluations
                .scheduled_start_day_and_generation(0, bacteria)
                .map(|(scheduled_day, _)| scheduled_day),
            Some(day as u32)
        );
        let index = shard.hgt_donor_index.as_ref().expect("donor index");
        assert!(index.infection_source_has(plane, 0));
        assert_eq!(
            shard.hgt_donor_at_phase_start(0, Some(plane), bacteria, mechanism, mask),
            replacement_active,
            "the level-agnostic source index is gated by the replacement level"
        );
        let context_log = commit_route_test_day(&mut shard, 1);
        let row = context_log
            .row(context_log.len() - 1)
            .expect("one committed context row");
        assert_published_context_matches_oracle(&shard, row);
    }
}
