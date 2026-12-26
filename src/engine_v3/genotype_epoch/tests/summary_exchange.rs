use super::*;

#[test]
fn applied_activity_includes_stopped_positive_decay_tail() {
    // Official 13e99a3's exposure predicate is positive drug LEVEL, not
    // current-course membership (rules/mod.rs:2470-2473): a course that
    // is no longer current still counts while its level decays. This
    // guard proves the output terms include a stopped course's lingering
    // positive level while the current-course mask/state is cleared.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (b_recip, drug, _mechanism, syndrome) = pick_activity_fixture(&program, None, None)
        .expect("fixture needs a potent mechanism-affected bacteria/drug pair");
    let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let record = push_route_test_infection(&mut shard, &program, 0, b_recip, ctx_m_bit, 0);
    shard.infections[b_recip].syndrome[record] = syndrome as u8;
    shard.treatments.start(0, drug, 0, 0.9);
    assert_ne!(
        shard.treatments.current_mask(0) & (1u64 << drug),
        0,
        "fixture requires the course to start current"
    );
    let stopped = shard
        .treatments
        .stop(0, drug)
        .expect("the started course must stop");
    assert!(
        stopped.level > INFECTION_EPS,
        "fixture requires a positive lingering level after the stop"
    );
    assert_eq!(
        shard.treatments.current_mask(0) & (1u64 << drug),
        0,
        "the stopped course must no longer be current"
    );
    shard.treatments.rebuild_activity_snapshot();

    shard.apply_activity(30_000, 0);

    let potency = program.pair_potency()[program.pair_index(b_recip, drug)];
    assert_eq!(
        shard.max_pure_activity_sum_by_bacteria[b_recip], potency,
        "the potency denominator must include the stopped positive tail"
    );
    assert!(
        shard.max_activity_sum_by_bacteria[b_recip] > 0.0
            && shard.activity_sum_by_bacteria[b_recip] > 0.0
            && shard.pure_activity_sum_by_bacteria[b_recip] > 0.0,
        "all applied output terms must include the lingering positive level"
    );
}

#[test]
fn applied_activity_output_gate_bounds_level_without_reacquisition() {
    // Official 13e99a3 computes `is_infected = level > INFECTION_EPS` at
    // the start of its daily bacterium loop (rules/mod.rs:5424), and its
    // applied observation lives inside the infected arm (:6434, 6567).
    // This guard pins ONLY v3's output-field predicate at and around the
    // threshold, with the scientific effect as a nonzero control. It does
    // NOT exercise v1's full lingering-band route (failed vs successful
    // reacquisition): v3 does not reacquire the retained record, so no
    // whole-trajectory equivalence is claimed here (see
    // V1SD-20260723-001).
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (b_recip, drug, _mechanism, syndrome) = pick_activity_fixture(&program, None, None)
        .expect("fixture needs a potent mechanism-affected bacteria/drug pair");
    let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let record = push_route_test_infection(&mut shard, &program, 0, b_recip, ctx_m_bit, 0);
    shard.infections[b_recip].syndrome[record] = syndrome as u8;
    shard.treatments.start(0, drug, 0, 0.731_234_567_89);
    shard.treatments.rebuild_activity_snapshot();

    // Nonzero control: well above the threshold, the record emits fields.
    shard.infections[b_recip].level[record] = 0.5;
    shard.apply_activity(30_000, 0);
    assert!(
        shard.activity_sum_by_bacteria[b_recip] > 0.0
            && shard.max_activity_sum_by_bacteria[b_recip] > 0.0
            && shard.pure_activity_sum_by_bacteria[b_recip] > 0.0
            && shard.max_pure_activity_sum_by_bacteria[b_recip] > 0.0,
        "control case must emit all four output fields"
    );
    let control_scientific = shard.infections[b_recip].antibiotic_effect[record];
    assert!(
        control_scientific > 0.0,
        "control case must apply a scientific effect"
    );

    // Boundary sweep: below, exactly at, and just above INFECTION_EPS.
    // The official predicate is strictly `level > INFECTION_EPS`, so the
    // exact-threshold case must emit zero fields; a mistaken `>=` fails.
    for (level, expect_fields) in [(0.0005f64, false), (INFECTION_EPS, false), (0.0015, true)] {
        shard.infections[b_recip].level[record] = level;
        shard.apply_activity(30_000, 0);
        let fields = [
            shard.activity_sum_by_bacteria[b_recip],
            shard.max_activity_sum_by_bacteria[b_recip],
            shard.pure_activity_sum_by_bacteria[b_recip],
            shard.max_pure_activity_sum_by_bacteria[b_recip],
        ];
        if expect_fields {
            assert!(
                fields.iter().all(|&value| value > 0.0),
                "level {level} must emit all four output fields"
            );
        } else {
            assert_eq!(
                fields.map(f64::to_bits),
                [0.0f64; 4].map(f64::to_bits),
                "level {level} must emit no output fields (strict > INFECTION_EPS)"
            );
        }
        // The v3 scientific effect is NOT gated by this output predicate:
        // it must stay nonzero below and exactly at INFECTION_EPS,
        // exposing that only the four output fields are gated while the
        // wider trajectory remains open.
        assert!(
            shard.infections[b_recip].antibiotic_effect[record] > 0.0,
            "scientific effect must remain nonzero at level {level}"
        );
    }
}

#[test]
fn infection_prevention_activity_matches_v1_full_precision_formula() {
    let program = V3ScientificProgram::from_default_store();
    let store = parameter_store();
    assert_eq!(
        program.antibiotic_infection_prevention_efficacy().to_bits(),
        store
            .globals
            .antibiotic_infection_prevention_efficacy
            .clamp(0.0, 1.0)
            .to_bits()
    );
    for (potency, level, resistance, max_resistance) in [
        (1.25, 0.75, 0.0, 10.0),
        (2.0, 1.5, 4.0, 10.0),
        (0.5, 0.25, 20.0, 10.0),
        (3.0, 2.0, 0.0, 0.0),
    ] {
        let normalized = if max_resistance <= f64::EPSILON {
            1.0
        } else {
            (resistance / max_resistance).clamp(0.0, 1.0)
        };
        let expected = potency * level * (1.0 - normalized);
        assert_eq!(
            infection_prevention_activity(potency, level, resistance, max_resistance).to_bits(),
            expected.to_bits()
        );
    }
}

#[test]
fn infection_level_step_matches_v1_arithmetic() {
    let cases: [(f64, f64, f64, f64, f64); 4] = [
        (0.25, 0.03, 0.01, 1.0, 10.0),
        (2.5, -0.02, 0.4, 0.75, 3.0),
        (0.001, -0.2, 1.0, 2.0, 5.0),
        (9.9, 4.0, 0.0, 1.0, 10.0),
    ];
    for (old_level, baseline, activity, response, max_level) in cases {
        let scaling = if old_level < 1.0 { old_level } else { 1.0 };
        let expected = (old_level + baseline - activity * response * scaling)
            .max(0.0)
            .min(max_level);
        assert_eq!(
            infection_level_step(old_level, baseline, activity, response, max_level).to_bits(),
            expected.to_bits()
        );
    }
}

#[test]
fn clearance_hazard_matches_v1_full_precision_formula() {
    let program = V3ScientificProgram::from_default_store();
    let store = parameter_store();
    let age_days_by_bucket = [0, 2 * 365, 10 * 365, 30 * 365, 60 * 365, 75 * 365];
    for bacteria_idx in [0usize, 5, 19, program.bacteria_count() - 1] {
        for (age_bucket, age_days) in age_days_by_bucket.into_iter().enumerate() {
            for immunodeficient in [false, true] {
                let level = 2.375;
                let duration = 9u16;
                let base = program.clearance_base_log_odds()
                    + program.clearance_bacteria_log_odds_adjustment()[bacteria_idx]
                    + program.clearance_age_log_odds_by_age_bucket()[age_bucket]
                    + if immunodeficient {
                        program.clearance_immunodeficient_log_odds_adjustment()
                    } else {
                        0.0
                    };
                let actual = clearance_hazard(
                    base,
                    level,
                    duration,
                    program.clearance_level_log_odds_per_unit(),
                );
                let expected = store.clearance.hazard_for(
                    bacteria_idx,
                    age_days,
                    immunodeficient,
                    level,
                    duration as u32,
                );
                assert_eq!(actual.to_bits(), expected.to_bits());
            }
        }
    }
}

#[test]
fn microbiome_clearance_matches_v1_full_precision_formula() {
    let program = V3ScientificProgram::from_default_store();
    let store = parameter_store();
    for bacteria_idx in [0usize, 5, 19, program.bacteria_count() - 1] {
        let baseline = store
            .bacteria
            .microbiome_clearance_probability_per_day(bacteria_idx)
            .clamp(1e-12, 1.0 - 1e-12);
        let base_log_odds = (baseline / (1.0 - baseline)).ln();
        assert_eq!(
            program.bacteria_microbiome_clearance_base_log_odds()[bacteria_idx].to_bits(),
            base_log_odds.to_bits()
        );
        // Derive duration eligibility from the representation independently
        // of the production predicate. The missing sentinel excludes the
        // term. Every valid day includes it, even day zero.
        for (acquired_day, timestep, antibiotic_log_odds, duration_applies) in [
            (MISSING_MICROBIOME_ACQUISITION_DAY, 25_550u64, 0.0, false),
            (0u32, 25_550u64, 0.0, true),
            (25_541, 25_550, 0.0, true),
            (25_541, 25_550, 2.375, true),
        ] {
            let mut expected_log_odds = base_log_odds + antibiotic_log_odds;
            if duration_applies {
                let days_carried = (timestep as i64 - acquired_day as i64) as f64;
                expected_log_odds += (days_carried
                    * store.globals.carriage_duration_log_odds_coefficient)
                    .max(store.globals.carriage_duration_max_log_odds_effect);
            }
            let expected = (1.0 / (1.0 + (-expected_log_odds).exp())).clamp(0.0, 1.0);
            let actual = microbiome_clearance_probability(
                program.bacteria_microbiome_clearance_base_log_odds()[bacteria_idx],
                acquired_day,
                timestep,
                program.carriage_duration_log_odds_coefficient(),
                program.carriage_duration_max_log_odds_effect(),
                antibiotic_log_odds,
            );
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
    }
}

#[test]
fn untreated_microbiome_clearance_is_a_treated_lower_bound() {
    let program = V3ScientificProgram::from_default_store();
    assert!(program.antibiotic_clearance_log_odds_per_unit_activity() >= 0.0);
    for bacteria_idx in [0usize, 5, 19, program.bacteria_count() - 1] {
        for (acquired_day, timestep) in [
            (MISSING_MICROBIOME_ACQUISITION_DAY, 25_550u64),
            (0u32, 25_550u64),
            (25_541, 25_550),
            (25_549, 25_550),
        ] {
            let baseline = microbiome_clearance_probability(
                program.bacteria_microbiome_clearance_base_log_odds()[bacteria_idx],
                acquired_day,
                timestep,
                program.carriage_duration_log_odds_coefficient(),
                program.carriage_duration_max_log_odds_effect(),
                0.0,
            );
            for antibiotic_log_odds in [0.0f64, 0.125, 1.0, 4.0, 16.0] {
                let treated = microbiome_clearance_probability(
                    program.bacteria_microbiome_clearance_base_log_odds()[bacteria_idx],
                    acquired_day,
                    timestep,
                    program.carriage_duration_log_odds_coefficient(),
                    program.carriage_duration_max_log_odds_effect(),
                    antibiotic_log_odds,
                );
                assert!(baseline <= treated);
            }
        }
    }
}

#[test]
fn conditional_antibiotic_clearance_reconstructs_total_daily_probability() {
    for (base, total) in [
        (0.0, 0.0),
        (0.0, 0.75),
        (0.05, 0.25),
        (0.25, 0.75),
        (0.9, 0.999),
        (1.0, 1.0),
    ] {
        let correction = conditional_clearance_probability(base, total);
        let reconstructed = base + (1.0 - base) * correction;
        assert!((reconstructed - total).abs() <= 4.0 * f64::EPSILON);
    }
}

#[test]
fn treatment_clearance_odds_form_matches_conditional_logistic_form() {
    for base_log_odds in [-8.0, -5.0, -2.0, -0.5, 1.0] {
        let base_odds = f64::exp(base_log_odds);
        let base_probability = base_odds / (1.0 + base_odds);
        for antibiotic_log_odds in [0.0, 0.125, 0.5, 1.75, 4.0] {
            let total_odds = base_odds * f64::exp(antibiotic_log_odds);
            let total_probability = total_odds / (1.0 + total_odds);
            let expected = conditional_clearance_probability(base_probability, total_probability);
            let actual = treatment_clearance_correction_probability(base_odds, antibiotic_log_odds);
            assert!((actual - expected).abs() <= 32.0 * f64::EPSILON);
        }
    }
}

#[cfg(all(feature = "native-c-kernels", target_arch = "x86_64"))]
#[test]
fn native_summary_reduction_matches_ordered_scalar_reduction() {
    if !std::is_x86_feature_detected!("avx512f") {
        return;
    }
    let worker_count = 5usize;
    let cell_count = 19usize;
    let slot_sum = (0..worker_count * cell_count)
        .map(|idx| UnsafeCell::new((idx % 31) as f64 * 0.125))
        .collect::<Vec<_>>();
    let slot_positive = (0..worker_count * cell_count)
        .map(|idx| UnsafeCell::new((idx % 7) as u64))
        .collect::<Vec<_>>();
    let global_sum = (0..cell_count)
        .map(|_| UnsafeCell::new(0.0))
        .collect::<Vec<_>>();
    let global_positive = (0..cell_count)
        .map(|_| UnsafeCell::new(0))
        .collect::<Vec<_>>();
    native_summary_reduce(
        &slot_sum,
        &slot_positive,
        worker_count,
        cell_count,
        0,
        cell_count,
        &global_sum,
        &global_positive,
    );
    for cell in 0..cell_count {
        let mut expected_sum = 0.0f64;
        let mut expected_positive = 0u64;
        for worker in 0..worker_count {
            let idx = worker * cell_count + cell;
            expected_sum += unsafe { *slot_sum[idx].get() };
            expected_positive += unsafe { *slot_positive[idx].get() };
        }
        assert_eq!(
            unsafe { *global_sum[cell].get() }.to_bits(),
            expected_sum.to_bits()
        );
        assert_eq!(unsafe { *global_positive[cell].get() }, expected_positive);
    }
}

#[test]
fn pipelined_epoch_exchange_reuses_generations_under_skew() {
    const PARTIES: usize = 8;
    const GENERATIONS: usize = 256;

    let coordinator = Arc::new(PipelinedEpochExchange::new(PARTIES));
    let last_calls = Arc::new(AtomicUsize::new(0));
    let mut joins = Vec::with_capacity(PARTIES);
    for worker_id in 0..PARTIES {
        let coordinator = Arc::clone(&coordinator);
        let last_calls = Arc::clone(&last_calls);
        joins.push(thread::spawn(move || {
            for generation in 1..=GENERATIONS {
                if (generation + worker_id * 3) % 11 == 0 {
                    thread::yield_now();
                }
                let target = coordinator.publish_arrive(|| {
                    last_calls.fetch_add(1, Ordering::AcqRel);
                });
                assert_eq!(target, generation);
                coordinator.wait_until_ready(target);
                if worker_id == generation % PARTIES {
                    coordinator
                        .committed_generation
                        .0
                        .store(target, Ordering::Release);
                } else {
                    coordinator.wait_until_committed(target);
                }
            }
        }));
    }
    for join in joins {
        join.join()
            .expect("pipelined exchange worker should finish");
    }
    assert_eq!(last_calls.load(Ordering::Acquire), GENERATIONS);
    assert_eq!(
        coordinator.ready_generation.0.load(Ordering::Acquire),
        GENERATIONS
    );
    assert_eq!(
        coordinator.committed_generation.0.load(Ordering::Acquire),
        GENERATIONS
    );
}

#[test]
fn reduction_can_finish_before_all_workers_arrive() {
    let queue = ReductionQueue::default();
    let cells = std::array::from_fn::<_, 17, _>(|_| AtomicUsize::new(0));
    let write = |owner: usize| assert_eq!(cells[owner].fetch_add(1, Ordering::Relaxed), 0);

    // Park the first claimant while one helper finishes every other range.
    // The helper cannot commit until the parked range has been published.
    thread::scope(|scope| {
        let (started, ready) = mpsc::channel();
        let (resume, paused) = mpsc::channel();
        let (queue, cells) = (&queue, &cells);
        let first = scope.spawn(move || {
            let last = queue.drain(cells.len(), |owner| {
                assert_eq!(owner, 0);
                started.send(()).unwrap();
                paused.recv().unwrap();
                write(owner);
            });
            assert!(last);
            assert!(cells.iter().all(|cell| cell.load(Ordering::Relaxed) == 1));
        });
        ready.recv().unwrap();
        assert!(!queue.drain(cells.len(), write));
        resume.send(()).unwrap();
        first.join().unwrap();
    });
    assert!(!queue.drain(cells.len(), |_| panic!("late duplicate claim")));

    queue.reset();
    assert!(queue.drain(cells.len(), |owner| {
        assert_eq!(cells[owner].fetch_add(1, Ordering::Relaxed), 1);
    }));
    assert!(cells.iter().all(|cell| cell.load(Ordering::Relaxed) == 2));
}

#[test]
#[should_panic(expected = "pipelined exchange (summary): a peer worker failed")]
fn failed_partition_never_counts_as_a_completed_summary() {
    let coordinator = PipelinedEpochExchange::new(2);
    let lost = std::panic::catch_unwind(|| {
        coordinator.daily.drain(2, |_| panic!("lost reduction"));
    });
    assert!(lost.is_err());
    assert!(!coordinator.daily.drain(2, |owner| assert_eq!(owner, 1)));
    coordinator.fault.set();
    coordinator.wait_for_summaries();
}

#[test]
fn cooperative_summaries_match_serial_and_synchronous_on_sparse_days() {
    let run = |lookahead, partitioned_summary, acquisition_events| {
        let mut config = route_test_config(4_096);
        config.worker_count = 4;
        config.acquisition_events = acquisition_events;
        let mut runtime = GenotypeEpochRuntime::new_with_exchange_mode_for_test(
            config,
            ExchangeModeOverride {
                lookahead,
                partitioned_summary,
                ratchet_writer_moved_for_test: false,
            },
        );
        runtime
            .regional_resistance_exchange
            .enable_writer(std::io::sink(), 1);
        let report = runtime.run(GenotypeEpochRunConfig {
            passes: 9,
            epoch_start: 0,
            seed: 0xA17E_5EED_D15E_A5E5,
            calibration_collect_stride: 2,
            clearance_prefetch_distance: 128,
        });
        let output = runtime
            .regional_resistance_exchange
            .finish()
            .unwrap()
            .unwrap();
        assert_eq!(output.rows, 5);
        assert_eq!(report.daily_summaries.len(), 5);
        assert_eq!(report.calibration_collect_count, 5);
        assert_eq!(
            report.profile_feedback_evaluations,
            if acquisition_events { 9 } else { 0 }
        );
        if partitioned_summary {
            for worker in &report.workers {
                let width = runtime.summary_exchange.cell_range(worker.worker_id).len();
                assert_eq!(worker.calibration_profile_cells, (width * 4 * 5) as u64);
            }
        }
        (
            output,
            report.checksum,
            report.calibration_profile_cells,
            runtime.profile_exchange.fingerprint(),
            [
                report.daily_summaries.fingerprint(),
                report.activity_summaries.fingerprint(),
                report.testing_summaries.fingerprint(),
                report.infection_context_summaries.fingerprint(),
                report.current_state_summaries.fingerprint(),
                report.resistance_summaries.fingerprint(),
                report.genotype_detail_summaries.fingerprint(),
            ],
        )
    };
    for acquisition_events in [false, true] {
        let synchronous = run(false, true, acquisition_events);
        assert_eq!(run(true, true, acquisition_events), synchronous);
        assert_eq!(run(true, false, acquisition_events), synchronous);
    }
}

#[test]
fn summary_exchange_single_reducer_matches_partitioned_reduction() {
    let workers = 5usize;
    let pair_count = 7usize;
    let partitioned = SummaryExchange::new(
        workers, 1, pair_count, 0, false, true, true, true, false, false,
    );
    let single = SummaryExchange::new(
        workers, 1, pair_count, 0, false, true, true, true, false, false,
    );
    partitioned.prepare_log(1);
    single.prepare_log(1);
    for worker_id in 0..workers {
        let mut infection = ResistanceGenotypeSummary::new(1, pair_count);
        let mut microbiome = ResistanceGenotypeSummary::new(1, pair_count);
        for pair in 0..pair_count {
            infection.sum_by_pair[pair] = (worker_id * 31 + pair * 3) as f64 * 0.125;
            infection.sum_q_by_pair[pair] = (5 + worker_id * 37 + pair * 11) as u64;
            infection.positive_by_pair[pair] = (worker_id * 7 + pair) as u64;
            infection.context_deltas.push(ResistanceContextDelta {
                pair: pair as u32,
                hospital_acquired_sum_q: (worker_id * 19 + pair * 2) as i64,
                hospitalized_positive: (worker_id * 5 + pair) as i64,
                hospitalized_sum_q: (worker_id * 13 + pair) as i64,
            });
            microbiome.sum_by_pair[pair] = (worker_id * 43 + pair * 5) as f64 * 0.0625;
            microbiome.sum_q_by_pair[pair] = (7 + worker_id * 41 + pair * 13) as u64;
            microbiome.positive_by_pair[pair] = (worker_id * 11 + pair * 2) as u64;
        }
        infection.records = (worker_id * 13 + 1) as u64;
        microbiome.records = (worker_id * 17 + 2) as u64;
        infection.positive_records_by_bacteria[0] = worker_id as u64 + 1;
        microbiome.positive_records_by_bacteria[0] = worker_id as u64 + 3;
        partitioned.publish(worker_id, &infection, &microbiome);
        single.publish(worker_id, &infection, &microbiome);
    }

    let partitioned_cells = (0..workers)
        .map(|worker_id| partitioned.reduce(worker_id))
        .sum::<u64>();
    let single_cells = single.reduce_all();
    assert_eq!(single_cells, partitioned_cells);
    assert_eq!(single.global_checksum(), partitioned.global_checksum());
    for cell in 0..pair_count * 2 {
        assert_eq!(unsafe { *single.global_sum_q[cell].get() }, unsafe {
            *partitioned.global_sum_q[cell].get()
        });
        assert_eq!(
            unsafe { *single.global_sum[cell].get() }.to_bits(),
            unsafe { *partitioned.global_sum[cell].get() }.to_bits()
        );
        assert_eq!(unsafe { *single.global_positive[cell].get() }, unsafe {
            *partitioned.global_positive[cell].get()
        });
    }
    for cell in 0..pair_count {
        assert_eq!(
            unsafe { *single.global_hospital_acquired_sum_q[cell].get() },
            unsafe { *partitioned.global_hospital_acquired_sum_q[cell].get() }
        );
        assert_eq!(
            unsafe { *single.global_hospitalized_positive[cell].get() },
            unsafe { *partitioned.global_hospitalized_positive[cell].get() }
        );
        assert_eq!(
            unsafe { *single.global_hospitalized_sum_q[cell].get() },
            unsafe { *partitioned.global_hospitalized_sum_q[cell].get() }
        );
    }
    assert_eq!(
        partitioned.positive_records_by_bacteria(ResistanceCompartment::Infection),
        single.positive_records_by_bacteria(ResistanceCompartment::Infection)
    );
    assert_eq!(
        partitioned.positive_records_by_bacteria(ResistanceCompartment::Microbiome),
        single.positive_records_by_bacteria(ResistanceCompartment::Microbiome)
    );
    partitioned.commit(77);
    single.commit(77);
    let partitioned_log = partitioned.take_log();
    let single_log = single.take_log();
    assert_eq!(partitioned_log.fingerprint(), single_log.fingerprint());
    let row = partitioned_log.row(0).unwrap();
    assert_eq!(row.epoch(), 77);
    assert_eq!(
        row.sum_by_pair(ResistanceCompartment::Infection)[3].to_bits(),
        ((0..workers)
            .map(|worker| (5 + worker * 37 + 3 * 11) as u64)
            .sum::<u64>() as f64
            / 65535.0)
            .to_bits()
    );
    assert_eq!(
        row.positive_by_pair(ResistanceCompartment::Microbiome)[5],
        unsafe { *partitioned.global_positive[pair_count + 5].get() }
    );
    assert_eq!(
        row.hospital_acquired_sum_by_pair()[2].to_bits(),
        (unsafe { *partitioned.global_hospital_acquired_sum_q[2].get() } as f64 / u16::MAX as f64)
            .to_bits()
    );
    assert_eq!(row.hospitalized_positive_by_pair()[4], unsafe {
        *partitioned.global_hospitalized_positive[4].get()
    });
    assert_eq!(row.hospitalized_sum_q_by_pair()[6], unsafe {
        *partitioned.global_hospitalized_sum_q[6].get()
    });
}

#[test]
fn s67_numerator_reduction_is_exact_across_owner_partitions() {
    // Redistribute q = [1, 2, 31] for one pair across publisher
    // layouts. Every reduction partition must yield the exact integer
    // sum_q = 34 and identical bits after a single conversion. Summing
    // in f64 would make the result sensitive to the partition.
    let x = |q: u64| q as f64 / u16::MAX as f64;
    assert_ne!(
        ((x(1) + x(2)) + x(31)).to_bits(),
        (x(1) + (x(2) + x(31))).to_bits(),
        "the legacy f64 path is association-dependent (C1 witness)"
    );
    let pair_count = 4usize;
    for workers in [1usize, 2, 3, 5] {
        let exchange = SummaryExchange::new(
            workers, 1, pair_count, 0, false, true, true, true, false, false,
        );
        exchange.prepare_log(1);
        // The SAME logical contributions q = [1, 2, 31] for pair 2,
        // netted over at most `workers` publishers (a publisher emits at
        // most one delta per pair, like the real drain), with the
        // publisher assignment and the reduction owner partition both
        // varying across layouts.
        let contributions = [1i64, 2, 31];
        let mut netted = vec![0i64; workers];
        for (idx, &q) in contributions.iter().enumerate() {
            netted[idx * workers / contributions.len()] += q;
        }
        for worker_id in 0..workers {
            let mut infection = ResistanceGenotypeSummary::new(1, pair_count);
            let microbiome = ResistanceGenotypeSummary::new(1, pair_count);
            if netted[worker_id] != 0 {
                infection.context_deltas.push(ResistanceContextDelta {
                    pair: 2,
                    hospital_acquired_sum_q: 0,
                    hospitalized_positive: 0,
                    hospitalized_sum_q: netted[worker_id],
                });
            }
            exchange.publish(worker_id, &infection, &microbiome);
        }
        for worker_id in 0..workers {
            exchange.reduce(worker_id);
        }
        exchange.commit(41);
        let log = exchange.take_log();
        let row = log.row(0).unwrap();
        assert_eq!(
            row.hospitalized_sum_q(0, 2),
            34,
            "exact S67 numerator across {workers} owner layouts"
        );
        assert_eq!(
            row.hospitalized_sum(0, 2).to_bits(),
            (34.0 / u16::MAX as f64).to_bits(),
            "identical single-boundary conversion across {workers} layouts"
        );
    }
}

#[test]
fn infection_mechanism_tracker_emits_sorted_net_stock_deltas() {
    let mut tracker = InfectionMechanismTracker::new(true, 2, 6);
    tracker.activate(0, (1 << 0) | (1 << 2));
    tracker.activate(0, 1 << 2);
    tracker.activate(1, 1 << 5);
    tracker.transition(0, 1 << 2, (1 << 1) | (1 << 2));
    tracker.deactivate(0, (1 << 0) | (1 << 2));

    assert_eq!(tracker.counts(), &[0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1]);
    let mut deltas = Vec::new();
    tracker.drain_into(&mut deltas);
    assert_eq!(
        deltas
            .iter()
            .map(|delta| (delta.cell, delta.change))
            .collect::<Vec<_>>(),
        vec![(1, 1), (2, 1), (11, 1)]
    );
    tracker.drain_into(&mut deltas);
    assert!(deltas.is_empty());

    tracker.transition(0, (1 << 1) | (1 << 2), 1 << 3);
    tracker.deactivate(1, 1 << 5);
    tracker.drain_into(&mut deltas);
    assert_eq!(
        deltas
            .iter()
            .map(|delta| (delta.cell, delta.change))
            .collect::<Vec<_>>(),
        vec![(1, -1), (2, -1), (3, 1), (11, -1)]
    );
    assert_eq!(tracker.counts(), &[0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0]);
}

#[test]
fn genotype_detail_exchange_matches_partitioned_reduction_and_typed_log() {
    let workers = 3usize;
    let bacteria_count = 2usize;
    let drug_count = 3usize;
    let mechanism_count = 4usize;
    let pair_count = bacteria_count * drug_count;
    let mechanism_cells = bacteria_count * mechanism_count;
    let partitioned = SummaryExchange::new(
        workers,
        bacteria_count,
        drug_count,
        mechanism_count,
        false,
        true,
        false,
        false,
        true,
        true,
    );
    let single = SummaryExchange::new(
        workers,
        bacteria_count,
        drug_count,
        mechanism_count,
        false,
        true,
        false,
        false,
        true,
        true,
    );
    partitioned.prepare_log(1);
    single.prepare_log(1);
    for worker in 0..workers {
        let mut infection =
            ResistanceGenotypeSummary::new_with_detail(bacteria_count, drug_count, true);
        let mut microbiome =
            ResistanceGenotypeSummary::new_with_detail(bacteria_count, drug_count, true);
        for pair in 0..pair_count {
            infection.sum_by_pair[pair] = (worker * 100 + pair) as f64;
            microbiome.sum_by_pair[pair] = (worker * 200 + pair * 2) as f64;
            infection.positive_by_pair[pair] = (worker * 10 + pair) as u64;
            microbiome.positive_by_pair[pair] = (worker * 20 + pair) as u64;
            infection.mic_sum_by_pair[pair] = (worker * 300 + pair * 3) as f64;
            infection.mic_lt2_by_pair[pair] = (worker * 30 + pair) as u64;
        }
        for cell in 0..mechanism_cells {
            infection.mechanism_deltas.push(MechanismCountDelta {
                cell: cell as u32,
                change: (worker + 1) as i64,
            });
        }
        for bacteria in 0..bacteria_count {
            infection.positive_records_by_bacteria[bacteria] = (worker * 7 + bacteria) as u64;
            microbiome.positive_records_by_bacteria[bacteria] = (worker * 11 + bacteria + 5) as u64;
            microbiome.majority_records_by_bacteria[bacteria] = (worker * 3 + bacteria + 1) as u64;
        }
        infection.records = worker as u64 + 1;
        microbiome.records = worker as u64 + 7;
        partitioned.publish(worker, &infection, &microbiome);
        single.publish(worker, &infection, &microbiome);
    }

    for worker in 0..workers {
        partitioned.reduce(worker);
    }
    single.reduce_all();
    assert_eq!(partitioned.global_checksum(), single.global_checksum());
    for cell in 0..partitioned.global_sum.len() {
        assert_eq!(
            unsafe { *partitioned.global_sum[cell].get() }.to_bits(),
            unsafe { (*single.global_sum[cell].get()).to_bits() }
        );
        assert_eq!(
            unsafe { *partitioned.global_positive[cell].get() },
            unsafe { *single.global_positive[cell].get() }
        );
    }
    for cell in 0..mechanism_cells {
        assert_eq!(
            unsafe { *partitioned.global_mechanism_counts[cell].get() },
            6
        );
        assert_eq!(unsafe { *single.global_mechanism_counts[cell].get() }, 6);
    }
    assert_eq!(
        partitioned.microbiome_majority_records_by_bacteria(),
        single.microbiome_majority_records_by_bacteria()
    );

    partitioned.commit(91);
    single.commit(91);
    let partitioned_log = partitioned.take_genotype_detail_log();
    let single_log = single.take_genotype_detail_log();
    assert_eq!(partitioned_log.fingerprint(), single_log.fingerprint());
    let row = partitioned_log.row(0).unwrap();
    assert_eq!(row.epoch(), 91);
    assert_eq!(row.mechanism_counts(), &[6; 8]);
    assert_eq!(row.microbiome_resistant_by_bacteria(), &[48, 51]);
    assert_eq!(row.microbiome_majority_by_bacteria(), &[12, 15]);
    assert_eq!(row.microbiome_minority_by_bacteria(), &[36, 36]);
}

#[test]
fn summary_exchange_reduces_all_owner_shards() {
    let workers = 4usize;
    let pair_count = 3usize;
    let exchange = Arc::new(SummaryExchange::new(
        workers, 1, pair_count, 0, false, true, true, true, false, false,
    ));
    let mut joins = Vec::new();
    for worker_id in 0..workers {
        let exchange = Arc::clone(&exchange);
        joins.push(thread::spawn(move || {
            let mut infection = ResistanceGenotypeSummary::new(1, pair_count);
            let mut microbiome = ResistanceGenotypeSummary::new(1, pair_count);
            for pair in 0..pair_count {
                infection.sum_by_pair[pair] = (worker_id * 10 + pair) as f64;
                infection.positive_by_pair[pair] = (worker_id + pair) as u64;
                infection.context_deltas.push(ResistanceContextDelta {
                    pair: pair as u32,
                    hospital_acquired_sum_q: (worker_id * 7 + pair) as i64,
                    hospitalized_positive: (worker_id * 3 + pair) as i64,
                    hospitalized_sum_q: (worker_id * 17 + pair) as i64,
                });
                microbiome.sum_by_pair[pair] = (worker_id * 100 + pair) as f64;
                microbiome.positive_by_pair[pair] = (worker_id * 2 + pair) as u64;
            }
            infection.records = worker_id as u64 + 1;
            microbiome.records = worker_id as u64 + 11;
            infection.positive_records_by_bacteria[0] = worker_id as u64 + 2;
            microbiome.positive_records_by_bacteria[0] = worker_id as u64 + 5;
            exchange.collect(worker_id, &infection, &microbiome).1
        }));
    }
    assert_eq!(
        joins
            .into_iter()
            .filter_map(|join| join.join().expect("summary worker should finish"))
            .count(),
        1
    );
    for pair in 0..pair_count {
        let expected_infection = (0..workers)
            .map(|worker| (worker * 10 + pair) as f64)
            .sum::<f64>();
        let expected_microbiome = (0..workers)
            .map(|worker| (worker * 100 + pair) as f64)
            .sum::<f64>();
        // SAFETY: every collection thread has completed both exchange barriers.
        assert_eq!(
            unsafe { *exchange.global_sum[pair].get() },
            expected_infection
        );
        assert_eq!(
            unsafe { *exchange.global_sum[pair_count + pair].get() },
            expected_microbiome
        );
        assert_eq!(
            unsafe { *exchange.global_hospital_acquired_sum_q[pair].get() },
            (0..workers)
                .map(|worker| (worker * 7 + pair) as u64)
                .sum::<u64>()
        );
        assert_eq!(
            unsafe { *exchange.global_hospitalized_positive[pair].get() },
            (0..workers)
                .map(|worker| (worker * 3 + pair) as u64)
                .sum::<u64>()
        );
    }
    assert_eq!(exchange.global_records[0].load(Ordering::Relaxed), 10);
    assert_eq!(exchange.global_records[1].load(Ordering::Relaxed), 50);
    assert_eq!(
        exchange.positive_records_by_bacteria(ResistanceCompartment::Infection),
        &[14]
    );
    assert_eq!(
        exchange.positive_records_by_bacteria(ResistanceCompartment::Microbiome),
        &[26]
    );
}

#[test]
fn genotype_epoch_runtime_uses_owner_shards_and_bounded_profiles() {
    let mut runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people: 10_000,
        worker_count: 4,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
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
    });
    let report = runtime.run(GenotypeEpochRunConfig {
        passes: 16,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    assert_eq!(report.people, 10_000);
    assert_eq!(report.worker_count, 4);
    assert!(report.carriage_records > report.people);
    assert!(report.infection_records > 0);
    assert!(report.treatment_records > 0);
    assert!(report.mechanism_events > 0);
    assert!(report.activity_pairs > 0);
    assert!(
        report
            .workers
            .iter()
            .map(|worker| worker.activity_deferred_records)
            .sum::<u64>()
            > 0,
        "runtime fixture must defer acquisition-day resistance/activity work"
    );
    assert!(report.immune_clearance_events > 0);
    assert!(report.microbiome_acquisition_events > 0);
    assert!(report.infection_acquisition_events > 0);
    assert!(report.infection_updates >= report.infection_records as u64);
    assert!(report.symptom_onset_evaluations > 0);
    assert!(report.sepsis_onset_evaluations > 0);
    assert!(report.bacterial_test_evaluations > 0);
    assert!(report.bacterial_identifications > 0);
    assert!(report.resistance_test_evaluations > 0);
    assert!(report.resistance_tests_initiated > 0);
    assert!(report.resistance_result_evaluations > 0);
    assert!(report.resistance_results > 0);
    assert!(report.diagnostic_records > 0);
    assert!(report.serious_resistance_records <= report.diagnostic_records);
    assert!(report.serious_resistance_people <= report.people);
    assert!(report.symptomatic_people <= report.symptomatic_infection_records);
    assert!(report.sepsis_people <= report.sepsis_infection_records);
    assert!(report.symptomatic_infection_records <= report.infection_records);
    assert!(report.sepsis_infection_records <= report.infection_records);
    assert!(report.hospital_admission_groups > 0);
    assert!(report.hospital_admission_candidates >= report.hospital_admissions);
    assert!(report.hospitalized_people <= report.people);
    assert_eq!(report.profile_feedback_evaluations, 16);
    assert!(report.mortality_acute_people > 0);
    assert!(report.mortality_background_groups > 0);
    assert!(report.mortality_toxicity_groups > 0);
    assert_eq!(
        report.alive_people + report.deaths_total as usize,
        report.people
    );
    assert_eq!(
        report.deaths_total,
        report.deaths_background
            + report.deaths_sepsis
            + report.deaths_infection_non_sepsis
            + report.deaths_drug_toxicity
    );
    assert_eq!(report.calibration_collect_count, 16);
    assert!(report.calibration_profile_cells > 0);
    assert!(report.calibration_profile_cells < 10_000_000);
    assert_eq!(report.daily_summaries.len(), 16);
    let final_summary = report.daily_summaries.row(15).unwrap();
    assert_eq!(final_summary.epoch(), 25_565);
    assert_eq!(
        final_summary.scalar(DailyScalar::TotalPopulation),
        report.alive_people as u64
    );
    assert_eq!(
        final_summary.scalar(DailyScalar::UnbornPopulation),
        report.unborn_people as u64
    );
    let s01_counts = final_summary.by_bacteria(DailyBacteriaCount::Infections);
    // S01 counts records strictly above epsilon at commit. Slab
    // occupancy gives an upper bound. For each bacterium, compare S01
    // with the independent active count and both S24 complement sums
    // in the context rows below.
    assert!(s01_counts.iter().sum::<u64>() <= report.infection_records as u64);
    let microbiome_presence = final_summary.by_bacteria(DailyBacteriaCount::MicrobiomePresence);
    assert!(microbiome_presence.iter().sum::<u64>() <= report.carriage_records as u64);
    // S17 follows the named microbiome-compartment policy. Exclude
    // H. pylori presence while retaining Treponema and E. cloacae.
    let h_pylori = BACTERIA_LIST
        .iter()
        .position(|&bacteria| bacteria == "helicobacter_pylori")
        .unwrap();
    let treponema = BACTERIA_LIST
        .iter()
        .position(|&bacteria| bacteria == "treponema_pallidum")
        .unwrap();
    assert_eq!(microbiome_presence[h_pylori], 0);
    assert!(
        microbiome_presence[treponema] > 0,
        "treponema carriage must remain visible in the presence surface"
    );
    let mut expected_resistant_microbiome = vec![0u64; BACTERIA_LIST.len()];
    for worker in &report.workers {
        for (expected, &count) in expected_resistant_microbiome.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .microbiome_resistant_post,
        ) {
            *expected += count;
        }
    }
    assert_eq!(
        expected_resistant_microbiome[h_pylori], 0,
        "the engine must never create H. pylori carriage"
    );
    assert_eq!(
        final_summary.by_bacteria(DailyBacteriaCount::MicrobiomeResistantPresence),
        expected_resistant_microbiome,
        "post-rule resistant microbiome stock must match the final genotype state"
    );
    assert_eq!(
        final_summary
            .by_bacteria(DailyBacteriaCount::SymptomaticInfections)
            .iter()
            .sum::<u64>(),
        report.symptomatic_infection_records as u64
    );
    assert_eq!(
        final_summary
            .by_bacteria(DailyBacteriaCount::SepsisInfections)
            .iter()
            .sum::<u64>(),
        report.sepsis_infection_records as u64
    );
    let summary_sum = |field| {
        (0..report.daily_summaries.len())
            .map(|row| report.daily_summaries.row(row).unwrap().scalar(field))
            .sum::<u64>()
    };
    assert_eq!(summary_sum(DailyScalar::Births), report.births);
    assert_eq!(summary_sum(DailyScalar::TotalDeaths), report.deaths_total);
    assert_eq!(
        summary_sum(DailyScalar::DeathsBackground),
        report.deaths_background
    );
    assert_eq!(summary_sum(DailyScalar::DeathsSepsis), report.deaths_sepsis);
    assert_eq!(
        summary_sum(DailyScalar::DeathsInfectionNonSepsis),
        report.deaths_infection_non_sepsis
    );
    assert_eq!(
        summary_sum(DailyScalar::DeathsDrugToxicity),
        report.deaths_drug_toxicity
    );
    let summary_bacteria_sum = |field| {
        (0..report.daily_summaries.len())
            .map(|row| {
                report
                    .daily_summaries
                    .row(row)
                    .unwrap()
                    .by_bacteria(field)
                    .iter()
                    .sum::<u64>()
            })
            .sum::<u64>()
    };
    assert_eq!(
        summary_sum(DailyScalar::MicrobiomeAcquisitionEvents),
        report.microbiome_acquisition_events
    );
    assert!(
        summary_bacteria_sum(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)
            + summary_bacteria_sum(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)
            <= report.microbiome_acquisition_events
    );
    assert_eq!(
        summary_sum(DailyScalar::MicrobiomeClearanceEvents),
        report.microbiome_clearance_events
    );
    assert!(
        summary_bacteria_sum(DailyBacteriaCount::MicrobiomeClearancesOnDrug)
            + summary_bacteria_sum(DailyBacteriaCount::MicrobiomeClearancesOffDrug)
            <= report.microbiome_clearance_events
    );
    assert_eq!(report.activity_summaries.len(), 16);
    let activity_layout = report.activity_summaries.layout();
    assert_eq!(activity_layout.bacteria_count(), BACTERIA_LIST.len());
    let final_activity = report.activity_summaries.row(15).unwrap();
    assert_eq!(final_activity.epoch(), 25_565);
    for field in DailyActivityField::ALL {
        let values = final_activity.by_bacteria(field);
        assert_eq!(values.len(), activity_layout.bacteria_count());
        assert!(values
            .iter()
            .all(|value| value.is_finite() && *value >= 0.0));
    }
    let activity = final_activity.by_bacteria(DailyActivityField::AppliedActivity);
    let max_activity = final_activity.by_bacteria(DailyActivityField::MaxPossibleAppliedActivity);
    let pure_activity =
        final_activity.by_bacteria(DailyActivityField::AppliedExposurePotencyRetained);
    let max_pure_activity = final_activity.by_bacteria(DailyActivityField::AppliedExposurePotency);
    let potential_activity =
        final_activity.by_bacteria(DailyActivityField::PotentialActivityExistingDrugs);
    let max_potential_activity =
        final_activity.by_bacteria(DailyActivityField::MaxPossiblePotentialActivityExistingDrugs);
    assert!(max_activity.iter().any(|&value| value != 0.0));
    assert!(max_potential_activity.iter().any(|&value| value != 0.0));
    // Current v1 stores each applied-activity numerator term as f16 before
    // summing it into the f64 row, so round-up may put it fractionally above
    // the unrounded maximum-possible applied activity.
    assert!(activity
        .iter()
        .zip(max_activity)
        .all(|(&value, &maximum)| value <= maximum * 1.001 + 1e-9));
    assert!(pure_activity
        .iter()
        .zip(max_pure_activity)
        .all(|(&value, &maximum)| value <= maximum));
    assert!(potential_activity
        .iter()
        .zip(max_potential_activity)
        .all(|(&value, &maximum)| value <= maximum));
    assert_ne!(report.activity_summaries.fingerprint(), 0);
    assert_eq!(report.testing_summaries.len(), 16);
    let testing_layout = report.testing_summaries.layout();
    assert_eq!(testing_layout.bacteria_count(), BACTERIA_LIST.len());
    let final_testing = report.testing_summaries.row(15).unwrap();
    assert_eq!(final_testing.epoch(), 25_565);
    let identified = final_testing.by_bacteria(DailyTestingField::IdentifiedInfections);
    let resistance_tested =
        final_testing.by_bacteria(DailyTestingField::ResistanceTestedInfections);
    // The final testing row includes this day's surviving identification
    // and AST changes. Its oracle scans the actual post-rule records.
    let mut expected_identified = vec![0u64; testing_layout.bacteria_count()];
    let mut expected_resistance_tested = vec![0u64; testing_layout.bacteria_count()];
    for worker in &report.workers {
        for (expected, &count) in expected_identified
            .iter_mut()
            .zip(&worker.schema6_output_oracle.as_ref().unwrap().identified)
        {
            *expected += count;
        }
        for (expected, &count) in expected_resistance_tested.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .resistance_ready,
        ) {
            *expected += count;
        }
    }
    assert_eq!(identified, expected_identified);
    assert_eq!(resistance_tested, expected_resistance_tested);
    assert_eq!(
        identified.iter().sum::<u64>(),
        report.diagnostic_records as u64
    );
    assert!(resistance_tested.iter().any(|&count| count != 0));
    assert!(resistance_tested
        .iter()
        .zip(identified)
        .all(|(&tested, &identified)| tested <= identified));
    assert_ne!(report.testing_summaries.fingerprint(), 0);
    assert_eq!(report.infection_context_summaries.len(), 16);
    let context_layout = report.infection_context_summaries.layout();
    assert_eq!(context_layout.bacteria_count(), BACTERIA_LIST.len());
    let final_context = report.infection_context_summaries.row(15).unwrap();
    assert_eq!(final_context.epoch(), 25_565);
    let carrier = final_context.by_bacteria(DailyInfectionContextField::CarrierInfections);
    let non_carrier = final_context.by_bacteria(DailyInfectionContextField::NonCarrierInfections);
    let hospitalized =
        final_context.by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections);
    let community =
        final_context.by_bacteria(DailyInfectionContextField::CurrentlyCommunityInfections);
    let resistant_carrier =
        final_context.by_bacteria(DailyInfectionContextField::ResistantCarrierInfections);
    let resistant_non_carrier =
        final_context.by_bacteria(DailyInfectionContextField::ResistantNonCarrierInfections);
    let resistant_hospitalized = final_context
        .by_bacteria(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections);
    let resistant_community = final_context
        .by_bacteria(DailyInfectionContextField::ResistantCurrentlyCommunityInfections);
    let mut expected_active = vec![0u64; context_layout.bacteria_count()];
    let mut expected_carrier = vec![0u64; context_layout.bacteria_count()];
    let mut expected_hospitalized = vec![0u64; context_layout.bacteria_count()];
    let mut expected_resistant = vec![0u64; context_layout.bacteria_count()];
    let mut expected_resistant_carrier = vec![0u64; context_layout.bacteria_count()];
    let mut expected_resistant_hospitalized = vec![0u64; context_layout.bacteria_count()];
    for worker in &report.workers {
        for (expected, &count) in expected_active.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::ActiveAboveEpsInfections as usize],
        ) {
            *expected += count;
        }
        for (expected, &count) in expected_carrier.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::CarrierInfections as usize],
        ) {
            *expected += count;
        }
        for (expected, &count) in expected_hospitalized.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::CurrentlyHospitalizedInfections as usize],
        ) {
            *expected += count;
        }
        for (expected, &count) in expected_resistant.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::ResistantInfections as usize],
        ) {
            *expected += count;
        }
        for (expected, &count) in expected_resistant_carrier.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::ResistantCarrierInfections as usize],
        ) {
            *expected += count;
        }
        for (expected, &count) in expected_resistant_hospitalized.iter_mut().zip(
            &worker.schema6_output_oracle.as_ref().unwrap().context
                [DailyInfectionContextStock::ResistantCurrentlyHospitalizedInfections as usize],
        ) {
            *expected += count;
        }
    }
    assert_eq!(carrier, expected_carrier);
    assert_eq!(hospitalized, expected_hospitalized);
    assert_eq!(resistant_carrier, expected_resistant_carrier);
    assert_eq!(resistant_hospitalized, expected_resistant_hospitalized);
    // For each bacterium compare S01 with the carrier/non-carrier and
    // hospital/community complement sums and the independent final scan
    // of records above epsilon.
    assert_eq!(
        s01_counts,
        &expected_active[..],
        "S01 must equal the independent above-epsilon active oracle per bacterium"
    );
    // Only above-epsilon stocks contribute to the eight public planes.
    // A record can occupy a slab without contributing.
    assert!(carrier
        .iter()
        .zip(non_carrier)
        .zip(&expected_active)
        .all(|((&carrier, &non_carrier), &total)| carrier + non_carrier == total));
    assert!(hospitalized
        .iter()
        .zip(community)
        .zip(&expected_active)
        .all(|((&hospital, &community), &total)| hospital + community == total));
    assert!(resistant_carrier
        .iter()
        .zip(resistant_non_carrier)
        .zip(&expected_resistant)
        .all(|((&carrier, &non_carrier), &total)| carrier + non_carrier == total));
    assert!(resistant_hospitalized
        .iter()
        .zip(resistant_community)
        .zip(&expected_resistant)
        .all(|((&hospital, &community), &total)| hospital + community == total));
    assert_ne!(report.infection_context_summaries.fingerprint(), 0);
    assert!(
        report.workers.iter().any(|worker| {
            let oracle = worker.schema6_output_oracle.as_ref().unwrap();
            worker.pre_rule_testing_identified_records_by_bacteria != oracle.identified
                || worker.pre_rule_mechanism_counts != oracle.mechanisms
                || oracle.microbiome_start.positive_records_by_bacteria
                    != oracle.microbiome_resistant_post
        }),
        "runtime fixture must change an affected observed stock during its final day"
    );
    assert_eq!(report.resistance_summaries.len(), 16);
    let resistance_layout = report.resistance_summaries.layout();
    assert_eq!(resistance_layout.bacteria_count(), BACTERIA_LIST.len());
    let final_resistance = report.resistance_summaries.row(15).unwrap();
    assert_eq!(final_resistance.epoch(), 25_565);
    let mut expected_hospital_acquired_sum_q = vec![0u64; resistance_layout.pair_count()];
    let mut expected_hospitalized_positive = vec![0u64; resistance_layout.pair_count()];
    let mut expected_hospitalized_sum_q = vec![0u64; resistance_layout.pair_count()];
    for worker in &report.workers {
        // The hospital-acquired acquisition plane is now exact integer
        // u16-grid numerators end to end: sum the per-worker snapshots
        // and require the single-boundary f64 conversion, with no
        // tolerance.
        for (expected, &sum_q) in expected_hospital_acquired_sum_q.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .infection
                .hospital_acquired_sum_q_by_pair,
        ) {
            *expected += sum_q;
        }
        for (expected, &count) in expected_hospitalized_positive.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .infection
                .hospitalized_positive_by_pair,
        ) {
            *expected += count;
        }
        // S67 uses post-rule active records and independent D01 care
        // tags, summed as exact integer numerators.
        for (expected, &sum_q) in expected_hospitalized_sum_q.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .infection
                .hospitalized_sum_q_by_pair,
        ) {
            *expected += sum_q;
        }
    }
    for (cell, (&actual, &expected_q)) in final_resistance
        .hospital_acquired_sum_by_pair()
        .iter()
        .zip(&expected_hospital_acquired_sum_q)
        .enumerate()
    {
        assert_eq!(
            actual.to_bits(),
            (expected_q as f64 / u16::MAX as f64).to_bits(),
            "hospital-acquired resistance numerator differs at cell {cell}: {actual} vs {expected_q}"
        );
    }
    assert_eq!(
        final_resistance.hospitalized_positive_by_pair(),
        expected_hospitalized_positive
    );
    assert_eq!(
        final_resistance.hospitalized_sum_q_by_pair(),
        expected_hospitalized_sum_q.as_slice(),
        "the S67 numerator plane must be exactly the independent post-rule tagged scans"
    );
    // Compare the final post-rule stocks with independent final-slab
    // counts summed across workers.
    let final_current_state = report.current_state_summaries.row(15).unwrap();
    let current_state_scan = sum_schema6_output_scans(&report.workers);
    assert_eq!(
        final_current_state.on_drug_by_drug(),
        current_state_scan.on_drug_by_drug.as_slice(),
        "final S58 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.infected_on_drug_by_pair(),
        current_state_scan.infected_on_drug_by_pair.as_slice(),
        "final S60 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.infected_and_on_drug_people(),
        current_state_scan.infected_and_on_drug_people,
        "final B13 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.with_resistance_people(),
        current_state_scan.with_resistance_people,
        "final B10 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.infected_people_by_syndrome(),
        current_state_scan.infected_people_by_syndrome.as_slice(),
        "final S81 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.infections_by_bacteria_syndrome(),
        current_state_scan
            .infections_by_bacteria_syndrome
            .as_slice(),
        "final S83 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.on_drug_by_region_drug(),
        current_state_scan.on_drug_by_region_drug.as_slice(),
        "final S68 row must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.living_by_region_age(),
        current_state_scan.living_by_region_age.as_slice(),
        "final shared B25/S84/S89 stock must equal the final-slab scan"
    );
    assert_eq!(
        final_current_state.hospitalized_by_region(),
        current_state_scan.hospitalized_by_region.as_slice(),
        "final S85 row must equal the final-slab scan"
    );
    for compartment in [
        ResistanceCompartment::Infection,
        ResistanceCompartment::Microbiome,
    ] {
        let sums = final_resistance.sum_by_pair(compartment);
        let positive = final_resistance.positive_by_pair(compartment);
        let mut expected_sums = vec![0u64; resistance_layout.pair_count()];
        let mut expected_positive = vec![0u64; resistance_layout.pair_count()];
        let mut expected_records = 0u64;
        for worker in &report.workers {
            let summary = match compartment {
                ResistanceCompartment::Infection => {
                    &worker.schema6_output_oracle.as_ref().unwrap().infection
                }
                ResistanceCompartment::Microbiome => {
                    &worker
                        .schema6_output_oracle
                        .as_ref()
                        .unwrap()
                        .microbiome_start
                }
            };
            for (expected, &value) in expected_sums.iter_mut().zip(&summary.sum_q_by_pair) {
                *expected += value;
            }
            for (expected, &value) in expected_positive.iter_mut().zip(&summary.positive_by_pair) {
                *expected += value;
            }
            expected_records += summary.records;
        }
        assert_eq!(sums.len(), resistance_layout.pair_count());
        assert_eq!(positive.len(), resistance_layout.pair_count());
        assert!(positive.iter().any(|&count| count != 0));
        for (cell, ((&sum, &expected_sum), (&count, &expected_count))) in sums
            .iter()
            .zip(&expected_sums)
            .zip(positive.iter().zip(&expected_positive))
            .enumerate()
        {
            assert_eq!(
                sum.to_bits(),
                (expected_sum as f64 / 65535.0).to_bits(),
                "stored-grid resistance sum differs at cell {cell}"
            );
            assert_eq!(count, expected_count);
            assert!(sum.is_finite() && sum >= 0.0);
            assert!(count <= expected_records);
            assert_eq!(sum == 0.0, count == 0);
        }
    }
    for bacteria in 0..resistance_layout.bacteria_count() {
        for drug in 0..resistance_layout.drug_count() {
            assert_eq!(
                final_resistance.hospitalized_positive(bacteria, drug)
                    + final_resistance.community_positive(bacteria, drug),
                final_resistance.positive(ResistanceCompartment::Infection, bacteria, drug,)
            );
        }
    }
    assert_ne!(report.resistance_summaries.fingerprint(), 0);
    assert_eq!(report.genotype_detail_summaries.len(), 16);
    let detail_layout = report.genotype_detail_summaries.layout();
    assert_eq!(detail_layout.bacteria_count(), BACTERIA_LIST.len());
    let final_detail = report.genotype_detail_summaries.row(15).unwrap();
    assert_eq!(final_detail.epoch(), 25_565);
    let mut expected_mic_sum = vec![0.0f64; detail_layout.pair_count()];
    let mut expected_mic_lt2 = vec![0u64; detail_layout.pair_count()];
    let mut expected_mechanisms = vec![0u64; detail_layout.mechanism_cell_count()];
    let mut expected_microbiome_resistant = vec![0u64; detail_layout.bacteria_count()];
    let mut expected_microbiome_minority = vec![0u64; detail_layout.bacteria_count()];
    let mut expected_microbiome_majority = vec![0u64; detail_layout.bacteria_count()];
    for worker in &report.workers {
        for (expected, &value) in expected_mic_sum.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .infection
                .mic_sum_by_pair,
        ) {
            *expected += value;
        }
        for (expected, &value) in expected_mic_lt2.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .infection
                .mic_lt2_by_pair,
        ) {
            *expected += value;
        }
        for (expected, &value) in expected_mechanisms
            .iter_mut()
            .zip(&worker.schema6_output_oracle.as_ref().unwrap().mechanisms)
        {
            *expected += value;
        }
        for (expected, &value) in expected_microbiome_resistant.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .microbiome_start
                .positive_records_by_bacteria,
        ) {
            *expected += value;
        }
        for ((expected, &positive), &majority) in expected_microbiome_minority
            .iter_mut()
            .zip(
                &worker
                    .schema6_output_oracle
                    .as_ref()
                    .unwrap()
                    .microbiome_start
                    .positive_records_by_bacteria,
            )
            .zip(
                &worker
                    .schema6_output_oracle
                    .as_ref()
                    .unwrap()
                    .microbiome_start
                    .majority_records_by_bacteria,
            )
        {
            *expected += positive - majority;
        }
        for (expected, &value) in expected_microbiome_majority.iter_mut().zip(
            &worker
                .schema6_output_oracle
                .as_ref()
                .unwrap()
                .microbiome_start
                .majority_records_by_bacteria,
        ) {
            *expected += value;
        }
    }
    for (cell, (&actual, &expected)) in final_detail
        .mic_sum_by_pair()
        .iter()
        .zip(&expected_mic_sum)
        .enumerate()
    {
        assert!(
            (actual - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "standardized MIC sum differs at cell {cell}: {actual} vs {expected}"
        );
    }
    assert_eq!(final_detail.mic_lt2_by_pair(), expected_mic_lt2);
    assert_eq!(final_detail.mechanism_counts(), expected_mechanisms);
    assert_eq!(
        final_detail.microbiome_resistant_by_bacteria(),
        expected_microbiome_resistant
    );
    assert_eq!(
        final_detail.microbiome_minority_by_bacteria(),
        expected_microbiome_minority
    );
    assert_eq!(
        final_detail.microbiome_majority_by_bacteria(),
        expected_microbiome_majority
    );
    assert!(final_detail
        .microbiome_minority_by_bacteria()
        .iter()
        .zip(final_detail.microbiome_majority_by_bacteria())
        .zip(final_detail.microbiome_resistant_by_bacteria())
        .all(|((&minority, &majority), &resistant)| { minority + majority == resistant }));
    assert_ne!(report.genotype_detail_summaries.fingerprint(), 0);
    assert!(report.profile_bytes < report.carriage_records * 64);
    assert_ne!(report.checksum, 0);
}

#[test]
fn lookahead_s24_rows_stay_pinned_to_their_epoch() {
    // With lookahead, day N commits during day N+1 after
    // progress_hospitalization has changed the live stocks. Compare each
    // S24 row with the same day in the synchronous run. Require both
    // resistant and non-resistant hospitalized counts to change during
    // the window so reading the next day's stocks would be visible.
    // Select all three exchange modes through the test constructor
    // without changing the process environment.
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 4_096,
        worker_count: 4,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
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
        passes: 10,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    // Lookahead + default partitioned summary reduction.
    let report_a = GenotypeEpochRuntime::new_with_exchange_mode_for_test(
        build_config(),
        ExchangeModeOverride {
            lookahead: true,
            partitioned_summary: true,
            ratchet_writer_moved_for_test: false,
        },
    )
    .run(run_config());
    // Lookahead + non-partitioned reduction.
    let report_c = GenotypeEpochRuntime::new_with_exchange_mode_for_test(
        build_config(),
        ExchangeModeOverride {
            lookahead: true,
            partitioned_summary: false,
            ratchet_writer_moved_for_test: false,
        },
    )
    .run(run_config());
    // Synchronous exchange: the epoch-correct oracle run.
    let report_b = GenotypeEpochRuntime::new_with_exchange_mode_for_test(
        build_config(),
        ExchangeModeOverride {
            lookahead: false,
            partitioned_summary: true,
            ratchet_writer_moved_for_test: false,
        },
    )
    .run(run_config());
    assert_eq!(report_a.infection_context_summaries.len(), 10);
    assert_eq!(report_b.infection_context_summaries.len(), 10);
    assert_eq!(report_c.infection_context_summaries.len(), 10);

    const CONTEXT_FIELDS: [DailyInfectionContextField; 8] = [
        DailyInfectionContextField::CarrierInfections,
        DailyInfectionContextField::NonCarrierInfections,
        DailyInfectionContextField::CurrentlyHospitalizedInfections,
        DailyInfectionContextField::CurrentlyCommunityInfections,
        DailyInfectionContextField::ResistantCarrierInfections,
        DailyInfectionContextField::ResistantNonCarrierInfections,
        DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections,
        DailyInfectionContextField::ResistantCurrentlyCommunityInfections,
    ];
    // Intermediate rows are the load-bearing evidence: the final row is
    // synchronously committed at loop exit in every mode and cannot
    // expose an epoch mix, so assert every row individually.
    for row_idx in 0..10 {
        let expected = report_b.infection_context_summaries.row(row_idx).unwrap();
        let lookahead = report_a.infection_context_summaries.row(row_idx).unwrap();
        let non_partitioned = report_c.infection_context_summaries.row(row_idx).unwrap();
        for field in CONTEXT_FIELDS {
            assert_eq!(
                lookahead.by_bacteria(field),
                expected.by_bacteria(field),
                "partitioned lookahead row {row_idx} field {field:?} must stay \
                 pinned to its own epoch"
            );
            assert_eq!(
                non_partitioned.by_bacteria(field),
                expected.by_bacteria(field),
                "non-partitioned lookahead row {row_idx} field {field:?} must \
                 stay pinned to its own epoch"
            );
        }
        let expected_s01 = report_b
            .daily_summaries
            .row(row_idx)
            .unwrap()
            .by_bacteria(DailyBacteriaCount::Infections);
        assert_eq!(
            report_a
                .daily_summaries
                .row(row_idx)
                .unwrap()
                .by_bacteria(DailyBacteriaCount::Infections),
            expected_s01,
            "partitioned lookahead row {row_idx} S01 must stay pinned to its own epoch"
        );
        assert_eq!(
            report_c
                .daily_summaries
                .row(row_idx)
                .unwrap()
                .by_bacteria(DailyBacteriaCount::Infections),
            expected_s01,
            "non-partitioned lookahead row {row_idx} S01 must stay pinned to its own epoch"
        );
    }

    // The scenario must actually move care state inside the lookahead
    // window, for BOTH the resistant and the non-resistant hospitalized
    // subpopulations, otherwise the comparison above proves nothing.
    let care_events = report_b.hospital_admissions + report_b.hospital_discharges;
    assert!(
        care_events > 0,
        "the oracle run must contain care transitions in the window"
    );
    let mut resistant_hospitalized_moved = false;
    let mut susceptible_hospitalized_moved = false;
    for row_idx in 1..10 {
        let previous = report_b
            .infection_context_summaries
            .row(row_idx - 1)
            .unwrap();
        let next = report_b.infection_context_summaries.row(row_idx).unwrap();
        let previous_hospitalized =
            previous.by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections);
        let next_hospitalized =
            next.by_bacteria(DailyInfectionContextField::CurrentlyHospitalizedInfections);
        let previous_resistant = previous
            .by_bacteria(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections);
        let next_resistant =
            next.by_bacteria(DailyInfectionContextField::ResistantCurrentlyHospitalizedInfections);
        for bacteria in 0..previous_hospitalized.len() {
            if previous_resistant[bacteria] != next_resistant[bacteria] {
                resistant_hospitalized_moved = true;
            }
            let previous_susceptible = previous_hospitalized[bacteria]
                .checked_sub(previous_resistant[bacteria])
                .expect("resistant hospitalized must never exceed hospitalized in the oracle");
            let next_susceptible = next_hospitalized[bacteria]
                .checked_sub(next_resistant[bacteria])
                .expect("resistant hospitalized must never exceed hospitalized in the oracle");
            if previous_susceptible != next_susceptible {
                susceptible_hospitalized_moved = true;
            }
        }
    }
    assert!(
        resistant_hospitalized_moved,
        "the oracle run must move resistant hospitalized infections between adjacent days"
    );
    assert!(
        susceptible_hospitalized_moved,
        "the oracle run must move non-resistant hospitalized infections between adjacent days"
    );
}

#[test]
fn profile_reservoir_fingerprints_match_across_exchange_modes() {
    // Compare the reservoir published through PendingEpochExchange in
    // synchronous, partitioned-pipelined and non-partitioned-pipelined
    // modes. Each route must change the initialized state, and the final
    // states must agree. The comparison cannot expose a seed swap or
    // pass-dependent key shared by all three routes. Separate phase and
    // key tests check seed separation and absolute-epoch semantics.
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 4_096,
        worker_count: 4,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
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
        passes: 10,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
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
    let mut baseline = None;
    for (name, mode) in modes {
        let mut runtime =
            GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(), mode);
        // Official fresh-start semantics: the long-lived cache is empty
        // until the first day's pre-rule observations are published at
        // that day's exchange boundary.
        let startup_profiles = runtime.profile_exchange.total_profiles();
        let startup_fingerprint = runtime.profile_exchange.fingerprint();
        let startup_census = runtime.profile_exchange.coverage_census();
        // SAFETY: construction is complete, no epoch is running, and this
        // test thread is the only observer of the fresh runtime.
        let startup_ratchet = unsafe { runtime.profile_exchange.regional_ratchet_snapshot() };
        assert_eq!(
            startup_profiles, 0,
            "the {name} fresh-start reservoir must be empty"
        );
        assert_eq!(
            startup_census,
            Default::default(),
            "the {name} fresh-start cache, archive, and prevalence surfaces must be zero"
        );
        assert!(
            startup_ratchet.iter().all(|&value| value == 0.0),
            "the {name} fresh-start regional ratchet must be zero"
        );
        let report = runtime.run(run_config());
        assert!(
            report.microbiome_acquisition_events > 0,
            "fixture must acquire profiles"
        );
        // Require at least one local-persistence sample incorporated into
        // carriage across ten acquisition passes. The typed counter records
        // incorporation, so sampling alone cannot satisfy the check.
        assert!(
            report.local_persistence_incorporations_carriage > 0,
            "the {name} pipeline must incorporate local-persistence carriage samples"
        );
        assert_eq!(report.completed_passes, 10);
        let fingerprint = runtime.profile_exchange.fingerprint();
        let post_census = runtime.profile_exchange.coverage_census();
        assert!(
            runtime.profile_exchange.total_profiles() > 0,
            "fixture must retain profiles"
        );
        assert!(
            post_census.community_profiles > 0
                && post_census.hospital_profiles > 0
                && post_census.community_resistant_records > 0
                && post_census.hospital_resistant_records > 0
                && post_census.nonempty_enriched_pairs > 0
                && post_census.positive_resistant_probability_pairs > 0
                && post_census.positive_prevalence_cells > 0
                && post_census.positive_empiric_max_cells > 0,
            "the {name} post-run coverage census is missing stored state: {post_census:?}"
        );
        assert!(
            post_census.established_mechanism_cells > 0
                && post_census.persistence_candidate_records > 0,
            "the {name} post-run persistence archive must be populated: {post_census:?}"
        );
        assert_ne!(
            fingerprint, startup_fingerprint,
            "a post-initialization profile-reservoir exchange must materially \
             change published retained state in the {name} pipeline"
        );
        // With 4,096 people over epochs 25,550..25,559, no community slot
        // reaches the 100-profile threshold. Comparing the all-zero ratchet
        // vectors here would give no evidence of correct updates.
        // `regional_ratchet_updates_only_on_the_annual_epoch_boundary`
        // requires nonzero state and compares bits across all three explicit
        // modes (synchronous and both pipelined variants).
        match baseline.replace(fingerprint) {
            None => {}
            Some(expected) => assert_eq!(
                expected, fingerprint,
                "the {name} pipeline must publish the identical reservoir state"
            ),
        }
    }
}
