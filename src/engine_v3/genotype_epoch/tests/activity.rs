use super::*;

#[test]
fn hierarchical_epoch_barrier_releases_all_numa_groups_each_generation() {
    let worker_groups = vec![0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2];
    let barrier = Arc::new(EpochBarrier::from_worker_groups(worker_groups));
    let completed = Arc::new(AtomicUsize::new(0));
    let generations = 200usize;
    let mut joins = Vec::new();
    for worker_id in 0..12usize {
        let barrier = Arc::clone(&barrier);
        let completed = Arc::clone(&completed);
        joins.push(thread::spawn(move || {
            for _ in 0..generations {
                barrier.wait_with_last(worker_id, || {
                    completed.fetch_add(1, Ordering::Relaxed);
                });
            }
        }));
    }
    for join in joins {
        join.join()
            .expect("hierarchical barrier worker should finish");
    }
    assert_eq!(completed.load(Ordering::Relaxed), generations);
}

#[test]
fn weighted_worker_ranges_cover_the_population_without_gaps() {
    assert_eq!(
        worker_population_range(usize::MAX, 2, None, 1),
        (usize::MAX / 2, usize::MAX)
    );
    assert_eq!(
        worker_population_range(usize::MAX, 2, Some(&[u32::MAX; 2]), 1),
        (usize::MAX / 2, usize::MAX)
    );
    let weights = [1, 2, 1];
    let ranges = (0..weights.len())
        .map(|worker| worker_population_range(100, weights.len(), Some(&weights), worker))
        .collect::<Vec<_>>();
    assert_eq!(ranges, vec![(0, 25), (25, 75), (75, 100)]);
    assert_eq!(
        worker_population_range(100, weights.len(), None, 1),
        (33, 66)
    );
}

#[test]
fn worker_ranges_do_not_wrap_near_the_integer_limit() {
    let third = usize::MAX / 3;
    let ranges = (0..3)
        .map(|worker| worker_population_range(usize::MAX, 3, None, worker))
        .collect::<Vec<_>>();
    assert_eq!(
        ranges,
        [(0, third), (third, 2 * third), (2 * third, usize::MAX)]
    );
}

#[test]
fn a_full_worker_keeps_every_index_below_the_missing_marker() {
    let organisms = BACTERIA_LIST.len();
    assert_eq!(MAX_PEOPLE_PER_WORKER, 102_261_126);
    let last_pair = microbiome_pair(MAX_PEOPLE_PER_WORKER - 1, organisms - 1, organisms);
    assert!(last_pair < u32::MAX);
    assert!((MAX_PEOPLE_PER_WORKER + 1) * organisms > u32::MAX as usize);

    // Check the shares that workers would really own. Nothing is allocated.
    for (people, workers, fits) in [
        (102_261_126, 1, true),
        (102_261_127, 1, false),
        (102_261_126, 2, true),
        (102_261_127, 2, true),
    ] {
        let accepted = (0..workers).all(|worker| {
            let (start, end) = worker_population_range(people, workers, None, worker);
            check_worker_storage(end - start).is_ok()
        });
        assert_eq!(accepted, fits, "{people} people, {workers} workers");
    }
}

#[test]
fn infection_slab_swap_remove_keeps_soa_columns_and_genotype_counts_aligned() {
    #[derive(Debug, PartialEq)]
    struct RecordSnapshot {
        person: u32,
        stream: u64,
        any_mask: u64,
        majority_mask: u64,
        profile: GenotypeProfileId,
        syndrome: u8,
        level_bits: u64,
        baseline_change_bits: u64,
        response_multiplier_bits: u64,
        level_at_treatment_start_bits: u64,
        days_on_treatment: i32,
        treatment_failure_assessed: u8,
        treatment_tracking_position: u32,
        drug_stopped_with_infection_day: i32,
        level_at_drug_cessation_bits: u64,
        stopped_drug: u8,
        restart_window_assessed: u8,
        restart_tracking_position: u32,
        antibiotic_effect_bits: u64,
        output_effective_drug_mask: u64,
        resistance_activity_eligible_day: u32,
        clearance_base_log_odds_bits: u64,
        clearance_duration_days: u16,
        clinical_flags: u8,
        sepsis_duration_days: u16,
        diagnostic_slot: u32,
        person_link: u32,
    }
    let snapshot = |slab: &InfectionSlab, record: usize| RecordSnapshot {
        person: slab.person[record],
        stream: slab.stream[record],
        any_mask: slab.any_mask[record],
        majority_mask: slab.majority_mask[record],
        profile: slab.profile[record],
        syndrome: slab.syndrome[record],
        level_bits: slab.level[record].to_bits(),
        baseline_change_bits: slab.baseline_change[record].to_bits(),
        response_multiplier_bits: slab.response_multiplier[record].to_bits(),
        level_at_treatment_start_bits: slab.level_at_treatment_start[record].to_bits(),
        days_on_treatment: slab.days_on_treatment[record],
        treatment_failure_assessed: slab.treatment_failure_assessed[record],
        treatment_tracking_position: slab.treatment_tracking_position[record],
        drug_stopped_with_infection_day: slab.drug_stopped_with_infection_day[record],
        level_at_drug_cessation_bits: slab.level_at_drug_cessation[record].to_bits(),
        stopped_drug: slab.stopped_drug[record],
        restart_window_assessed: slab.restart_window_assessed[record],
        restart_tracking_position: slab.restart_tracking_position[record],
        antibiotic_effect_bits: slab.antibiotic_effect[record].to_bits(),
        output_effective_drug_mask: slab.output_effective_drug_mask(record),
        resistance_activity_eligible_day: slab.resistance_activity_eligible_day[record],
        clearance_base_log_odds_bits: slab.clearance_base_log_odds[record].to_bits(),
        clearance_duration_days: slab.clearance_duration_days[record],
        clinical_flags: slab.clinical_flags[record],
        sepsis_duration_days: slab.sepsis_duration_days[record],
        diagnostic_slot: slab.diagnostic_slot[record],
        person_link: slab.person_link[record],
    };
    let program = V3ScientificProgram::from_default_store();
    let bacteria_idx = 5usize;
    let mut genotypes = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
    let mut slab = InfectionSlab::default();
    assert!(slab.output_effective_drug_mask.is_none());
    slab.enable_output_activity_tracking();
    for record in 0..3usize {
        let mask = 1u64 << ((record * 7 + 1) % program.mechanism_count());
        let profile = genotypes.activate_mask(&program, bacteria_idx, mask);
        slab.push(
            (record + 10) as u32,
            record as u64 + 20,
            mask,
            mask,
            profile,
            (record + 1) as u8,
            record as f64 + 0.5,
            0.01,
            1.0,
            (record + 30) as u32,
            -4.0,
            5,
            record != 0,
            record == 2,
            false,
        );
        slab.output_effective_drug_mask.as_mut().unwrap()[record] = 1u64 << record;
    }
    slab.mark_treatment_course(1, slab.level[1], 0.75);
    slab.mark_treatment_course(2, slab.level[2], 0.85);
    slab.mark_restart_tracking(1, 100, 3);
    slab.mark_restart_tracking(2, 101, 4);
    // Unique non-default sentinels on the tail record make a missed
    // swap_remove on any SoA column observable. The two frontier
    // positions are expected to reindex from 1 to 0 when the middle
    // record is removed.
    slab.baseline_change[2] = 0.023;
    slab.days_on_treatment[2] = 23;
    slab.treatment_failure_assessed[2] = 1;
    slab.level_at_drug_cessation[2] = 2.75;
    slab.restart_window_assessed[2] = 1;
    slab.antibiotic_effect[2] = 0.27;
    slab.clearance_base_log_odds[2] = -4.3;
    slab.clearance_duration_days[2] = 7;
    slab.sepsis_duration_days[2] = 9;
    slab.diagnostic_slot[2] = 1_234;
    slab.person_link[2] = 5_678;
    let mut expected_moved = snapshot(&slab, 2);
    assert_eq!(expected_moved.treatment_tracking_position, 1);
    assert_eq!(expected_moved.restart_tracking_position, 1);
    expected_moved.treatment_tracking_position = 0;
    expected_moved.restart_tracking_position = 0;
    let (removed, clinical_flags, diagnostic_slot, removed_link, moved_link) = slab.swap_remove(1);
    genotypes.deactivate(bacteria_idx, removed);
    assert_eq!(clinical_flags, INFECTION_HOSPITAL_ACQUIRED);
    assert_eq!(diagnostic_slot, NO_DIAGNOSTIC_SLOT);
    assert_eq!(removed_link, NO_PERSON_INFECTION_LINK);
    assert_eq!(moved_link, Some(5_678));
    assert_eq!(slab.len(), 2);
    assert_eq!(slab.person, vec![10, 12]);
    assert_eq!(
        snapshot(&slab, 1),
        expected_moved,
        "every tail column moves into the removed middle slot"
    );
    assert_eq!(
        slab.clinical_flags,
        vec![0, INFECTION_HOSPITAL_ACQUIRED | INFECTION_ANY_RESISTANCE]
    );
    assert_eq!(slab.stream.len(), slab.len());
    assert_eq!(slab.any_mask.len(), slab.len());
    assert_eq!(slab.majority_mask.len(), slab.len());
    assert_eq!(slab.profile.len(), slab.len());
    assert_eq!(slab.syndrome.len(), slab.len());
    assert_eq!(slab.level.len(), slab.len());
    assert_eq!(slab.baseline_change.len(), slab.len());
    assert_eq!(slab.response_multiplier.len(), slab.len());
    assert_eq!(slab.level_at_treatment_start.len(), slab.len());
    assert_eq!(slab.days_on_treatment.len(), slab.len());
    assert_eq!(slab.treatment_failure_assessed.len(), slab.len());
    assert_eq!(slab.treatment_tracking_position.len(), slab.len());
    assert_eq!(slab.drug_stopped_with_infection_day.len(), slab.len());
    assert_eq!(slab.level_at_drug_cessation.len(), slab.len());
    assert_eq!(slab.stopped_drug.len(), slab.len());
    assert_eq!(slab.restart_window_assessed.len(), slab.len());
    assert_eq!(slab.restart_tracking_position.len(), slab.len());
    assert_eq!(slab.antibiotic_effect.len(), slab.len());
    assert_eq!(
        slab.output_effective_drug_mask.as_ref().unwrap().len(),
        slab.len()
    );
    assert_eq!(slab.resistance_activity_eligible_day, vec![30, 32]);
    assert_eq!(slab.clearance_base_log_odds.len(), slab.len());
    assert_eq!(slab.clearance_duration_days.len(), slab.len());
    assert_eq!(slab.clinical_flags.len(), slab.len());
    assert_eq!(slab.sepsis_duration_days.len(), slab.len());
    assert_eq!(slab.diagnostic_slot.len(), slab.len());
    assert_eq!(slab.person_link.len(), slab.len());
    assert_eq!(slab.treatment_tracking_records, vec![1]);
    assert_eq!(slab.restart_tracking_records, vec![1]);
    slab.assert_tracking_invariants();
    let output_activity_capacity =
        slab.output_effective_drug_mask.as_ref().unwrap().capacity() * std::mem::size_of::<u64>();
    assert_eq!(
        slab.disable_output_activity_tracking(),
        output_activity_capacity
    );
    assert!(slab.output_effective_drug_mask.is_none());
    assert_eq!(genotypes.record_count(), 2);
}

#[test]
fn direct_microbiome_mask_resistance_matches_canonical_profiles() {
    let program = V3ScientificProgram::from_default_store();
    let mut genotypes = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
    let valid_mask = if program.mechanism_count() == 64 {
        u64::MAX
    } else {
        (1u64 << program.mechanism_count()) - 1
    };
    for bacteria in 0..program.bacteria_count() {
        for sample in 0..64u64 {
            let mask =
                splitmix64(sample ^ (bacteria as u64).rotate_left(29) ^ 0xA54F_F53A_5F1D_36F1)
                    & valid_mask;
            let id = genotypes.intern_canonical_mask(&program, bacteria, mask);
            let profile = genotypes.profile(bacteria, id);
            for (drug, &normalized) in profile.iter().enumerate() {
                let expected = normalized * program.max_resistance_level();
                assert_eq!(
                    microbiome_resistance_level_from_mask(&program, bacteria, drug, mask).to_bits(),
                    expected.to_bits(),
                    "bacteria={bacteria} drug={drug} mask={mask:#018x}"
                );
            }
        }
    }
}

#[test]
fn zero_mask_susceptible_fast_path_respects_resistance_domain_boundaries() {
    assert!(zero_mask_susceptible_fast_path_available(1.0));
    assert!(!zero_mask_susceptible_fast_path_available(0.0));
    assert!(!zero_mask_susceptible_fast_path_available(f64::EPSILON));
    assert!(!zero_mask_susceptible_fast_path_available(-1.0));
    assert!(!zero_mask_susceptible_fast_path_available(f64::INFINITY));
    assert!(!zero_mask_susceptible_fast_path_available(f64::NAN));
}

#[test]
fn zero_mask_susceptible_fast_path_matches_canonical_activity() {
    let program = V3ScientificProgram::from_default_store();
    let exposures = (0..program.drug_count())
        .map(|drug| TreatmentActivityExposure {
            level: ((drug % 5) + 1) as f64 * 0.19,
            drug: drug as u64,
        })
        .collect::<Vec<_>>();

    for bacteria in [0usize, 5, 18, program.bacteria_count() - 1] {
        let pair_potency_row = unsafe {
            program
                .pair_potency()
                .as_ptr()
                .add(bacteria * program.drug_count())
        };
        let actual = microbiome_antibiotic_activity_from_mask(
            &program,
            pair_potency_row,
            &exposures,
            bacteria,
            0,
        );
        let mut expected_log_odds = 0.0f64;
        for exposure in &exposures {
            let drug = exposure.drug as usize;
            let normalized_resistance = program.canonical_microbiome_resistance(bacteria, drug, 0);
            let activity = (program.pair_potency()[program.pair_index(bacteria, drug)]
                * exposure.level
                * (1.0 - normalized_resistance))
                .max(0.0);
            if activity > 0.1 {
                expected_log_odds +=
                    activity * program.antibiotic_clearance_log_odds_per_unit_activity();
            }
        }
        assert_eq!(
            actual.to_bits(),
            expected_log_odds.to_bits(),
            "bacteria={bacteria}"
        );
    }
}

#[test]
fn sparse_microbiome_activity_matches_dense_profile_arithmetic() {
    let program = V3ScientificProgram::from_default_store();
    let mut genotypes = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Microbiome);
    let exposures = (0..program.drug_count())
        .map(|drug| MicrobiomeProgressionExposure {
            level: ((drug % 7) + 1) as f64 * 0.17,
            potency_base: (drug * program.bacteria_count()) as u32,
            drug: drug as u8,
        })
        .collect::<Vec<_>>();

    for (bacteria, mask) in [(0, 0), (5, 1), (11, 0x8421), (23, 0x2345_6789_ABCD)] {
        let id = genotypes.intern_canonical_mask(&program, bacteria, mask);
        let profile = genotypes.profile(bacteria, id);
        let actual = microbiome_antibiotic_activity_from_exposures(
            &program,
            program.pair_potency_by_drug().as_ptr(),
            bacteria,
            &exposures,
            mask,
        );

        let mut expected_log_odds = 0.0f64;
        for exposure in &exposures {
            let drug = exposure.drug as usize;
            let normalized_resistance = profile[drug];
            let activity = (program.pair_potency()[program.pair_index(bacteria, drug)]
                * exposure.level
                * (1.0 - normalized_resistance))
                .max(0.0);
            if activity > 0.1 {
                expected_log_odds +=
                    activity * program.antibiotic_clearance_log_odds_per_unit_activity();
            }
        }
        assert_eq!(actual.to_bits(), expected_log_odds.to_bits());
    }
}

#[test]
fn diagnostic_slots_reuse_cold_state_without_aliasing_live_records() {
    let program = V3ScientificProgram::from_default_store();
    let bacteria_idx = 5usize;
    let mut genotypes = ResistanceGenotypeTable::new(&program, ResistanceCompartment::Infection);
    let profile = genotypes.activate_mask(&program, bacteria_idx, 0x0040_0002);
    let mut diagnostics = DiagnosticStore::default();

    let first = diagnostics.allocate();
    let second = diagnostics.allocate();
    diagnostics.initiate(first, 25_550);
    genotypes.retain_profile(bacteria_idx, profile);
    diagnostics.set_result(first, profile, 0x20);
    assert_eq!(diagnostics.active_records(), 2);

    let retained = diagnostics.release(first);
    genotypes.release_profile(bacteria_idx, retained);
    let recycled = diagnostics.allocate();
    assert_eq!(recycled, first);
    assert_eq!(diagnostics.initiated_day(recycled), NO_DIAGNOSTIC_DAY);
    assert!(!diagnostics.result_profile(recycled).is_valid());
    assert_eq!(diagnostics.active_records(), 2);

    diagnostics.release(recycled);
    diagnostics.release(second);
    genotypes.deactivate(bacteria_idx, profile);
    assert_eq!(diagnostics.active_records(), 0);
}

#[test]
fn activity_terms_preserve_v3_full_precision_science_formula() {
    // V3 deliberately keeps the infection-level scientific effect in f64.
    // The separately tested output projection applies current-v1 storage
    // precision without feeding that rounding back into v3 science.
    let program = V3ScientificProgram::from_default_store();
    let store = parameter_store();
    for bacteria_idx in [0usize, 5, 18, program.bacteria_count() - 1] {
        for drug_idx in 0..program.drug_count() {
            for syndrome_idx in 0..program.syndrome_count() {
                let drug_level = 0.375 + drug_idx as f64 * 0.001;
                let any_r = program.max_resistance_level() * 0.37;
                let actual = activity_terms(
                    &program,
                    bacteria_idx,
                    drug_idx,
                    syndrome_idx,
                    drug_level,
                    any_r,
                );
                let potency = store.drug_bacteria.potency(bacteria_idx, drug_idx);
                let penetration = store.syndrome.drug_penetration(syndrome_idx, drug_idx);
                let susceptible = 1.0 - any_r / store.globals.max_resistance_level;
                let max_activity = potency * drug_level * penetration;
                let expected = [
                    max_activity * susceptible,
                    max_activity,
                    potency * susceptible,
                    potency,
                ];
                assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
            }
        }
    }
}

#[test]
fn current_v1_output_activity_projection_matches_u16_and_f16_storage() {
    let program = V3ScientificProgram::from_default_store();
    let bacteria_idx = 5usize;
    let drug_idx = (0..program.drug_count())
        .find(|&drug| program.pair_potency()[program.pair_index(bacteria_idx, drug)] > 0.0)
        .expect("activity projection fixture needs a potent drug");
    let syndrome_idx = 3usize;
    let level = 0.731_234_567_89;
    let any_r = 0.371_234_567_89;
    let actual = current_v1_output_activity_terms(
        &program,
        bacteria_idx,
        drug_idx,
        syndrome_idx,
        level,
        any_r,
    );
    let encoded_any_r = (any_r.clamp(0.0, 1.0) * u16::MAX as f64).round() as u16;
    let stored_any_r = encoded_any_r as f64 / u16::MAX as f64;
    let potency = program.pair_potency()[program.pair_index(bacteria_idx, drug_idx)];
    let penetration =
        program.syndrome_drug_penetration()[syndrome_idx * program.drug_count() + drug_idx];
    let susceptible = 1.0 - stored_any_r / program.max_resistance_level();
    let maximum = potency * level * penetration;
    let expected = [
        half::f16::from_f64(maximum * susceptible).to_f64(),
        maximum,
        potency * susceptible,
        potency,
    ];
    assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
    assert_ne!(
        actual[0].to_bits(),
        activity_terms(&program, bacteria_idx, drug_idx, syndrome_idx, level, any_r,)[0].to_bits(),
        "fixture must expose current-v1's stored activity precision"
    );
}

#[test]
fn applied_activity_output_is_one_pre_hgt_stage_snapshot() {
    // OUT-03A.2 dynamic guard for current v1's coherent
    // AppliedActivityObservation contract, introduced at ec4947f and
    // unchanged through official tip 13e99a3. All four planes are
    // accumulated where antibiotic activity is applied, before HGT. This
    // fixture then mutates both recipient resistance and treatment state so
    // any post-stage reconstruction changes every plane. A same-day
    // infection is present but ineligible for this activity stage: it
    // contributes a zero stored numerator with all three denominator
    // fields from the acquired profile, exactly as official 13e99a3's
    // applied-observation emits (rules/mod.rs:6112, 6306-6346, 6567,
    // 2469-2494 at 13e99a3).
    fn push_fixture_infection(
        shard: &mut GenotypeShard,
        program: &V3ScientificProgram,
        person: usize,
        bacteria: usize,
        mask: u64,
        syndrome: u8,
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
            false,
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
        // Keep the current-state tracker in sync with this above-epsilon
        // insertion, as the production hook does.
        current_state::infection_activated(
            &shard.daily_summary_exchange,
            &mut shard.current_state,
            shard.worker_id,
            person,
            bacteria,
            usize::from(syndrome),
            program.included_in_clinical_population_summary(bacteria),
            shard
                .infection_genotypes
                .profile_has_any_stored_positive(bacteria, profile),
            shard.treatments.current_mask(person),
            program.drug_count(),
        );
        record
    }

    fn expected_output_terms(
        shard: &GenotypeShard,
        program: &V3ScientificProgram,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        profile: &[f64],
    ) -> [f64; 4] {
        // Independent re-expression of official 13e99a3's exact arithmetic
        // and accumulation: positive-level eligibility, canonical drug
        // order, numerator grouped as potency * (level * penetration) *
        // susceptible, max-possible as potency * level * penetration,
        // pure as potency * clamp(1 - normalized). This must NOT call
        // current_v1_output_activity_terms, so a wrong grouping inside the
        // production projection fails the guard.
        let mut exposures = shard
            .treatments
            .activity_exposures_for_person(person)
            .to_vec();
        exposures.retain(|exposure| exposure.level > 0.0);
        exposures.sort_unstable_by_key(|exposure| exposure.drug);
        let mut totals = [0.0f64; 4];
        for exposure in exposures {
            let drug = exposure.drug as usize;
            let potency = program.pair_potency()[program.pair_index(bacteria, drug)];
            let penetration =
                program.syndrome_drug_penetration()[syndrome * program.drug_count() + drug];
            let stored_any_r = current_v1_bounded_resistance(profile[drug]);
            let normalized_any_r = if program.max_resistance_level() > 0.0 {
                stored_any_r / program.max_resistance_level()
            } else {
                0.0
            };
            let susceptible_fraction = (1.0 - normalized_any_r).clamp(0.0, 1.0);
            let effective_drug_level = exposure.level * penetration;
            totals[0] +=
                half::f16::from_f64(potency * effective_drug_level * susceptible_fraction).to_f64();
            totals[1] += potency * exposure.level * penetration;
            totals[2] += potency * susceptible_fraction;
            totals[3] += potency;
        }
        totals
    }

    fn expected_scientific_activity(
        shard: &GenotypeShard,
        program: &V3ScientificProgram,
        person: usize,
        bacteria: usize,
        syndrome: usize,
        profile: &[f64],
    ) -> f64 {
        let mut exposures = shard
            .treatments
            .activity_exposures_for_person(person)
            .to_vec();
        exposures.retain(|exposure| exposure.level > 0.0);
        exposures.sort_unstable_by_key(|exposure| exposure.drug);
        let mut total = 0.0;
        for exposure in exposures {
            total += activity_terms(
                program,
                bacteria,
                exposure.drug as usize,
                syndrome,
                exposure.level,
                profile[exposure.drug as usize],
            )[0];
        }
        total
    }

    let people = 1usize;
    let worker_count = 1usize;
    let program = Arc::new(V3ScientificProgram::from_default_store());
    let programs = CompiledScientificPrograms::from_program(Arc::clone(&program), people, 0.5, 64);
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
        crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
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
        false,
        true,
        false,
        false,
        drug_count,
        false,
        false,
    ));
    let config = GenotypeEpochRuntimeConfig {
        people,
        worker_count,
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
    };
    let mut shard = GenotypeShard::new(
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

    // SyntheticStress may pre-seed person 0; reset all person-scoped infection,
    // treatment, and microbiome state so the four activity planes reflect exactly
    // this fixture. The donor index is dropped so the forced commit below does not
    // have to maintain it (its upkeep is guarded by the HGT donor-index tests).
    for infection in shard.infections.iter_mut() {
        *infection = InfectionSlab::default();
    }
    shard.person_infections = PersonInfectionIndex::new(people);
    shard.active_infections_by_person = vec![0; people];
    shard.active_clinical_infections_by_person = vec![0; people];
    shard.treatments = TreatmentExposureStore::new(people);
    shard.microbiomes =
        DenseMicrobiomeStore::new(people, bacteria_count, program.mechanism_count());
    shard.hgt_donor_index = None;

    let (b_recip, drug, mechanism, syndrome) = pick_activity_fixture(&program, None, None)
        .expect("fixture needs a potent mechanism-affected bacteria/drug pair");
    let (b_deferred, deferred_drug, deferred_mechanism, deferred_syndrome) =
        pick_activity_fixture_with(&program, Some(b_recip), Some(drug), true)
            .expect("fixture needs a second distinct bacterium and drug");

    let epoch = 26_000u64;
    let seed = 0xA2C7_1D3E_5F40_6B7Eu64;
    let record = push_fixture_infection(&mut shard, &program, 0, b_recip, 0, syndrome as u8, 0);
    let deferred_record = push_fixture_infection(
        &mut shard,
        &program,
        0,
        b_deferred,
        1u64 << deferred_mechanism,
        deferred_syndrome as u8,
        (epoch + 1) as u32,
    );
    shard.treatments.start(0, drug, 0, 0.731_234_567_89);
    shard
        .treatments
        .start(0, deferred_drug, 0, 0.619_876_543_21);
    shard.treatments.rebuild_activity_snapshot();
    assert_eq!(
        shard.treatments.current_mask(0),
        (1u64 << drug) | (1u64 << deferred_drug)
    );

    // Leg 1: apply_activity captures all four observables from one state.
    shard.apply_activity(epoch, seed);
    let staged = [
        shard.activity_sum_by_bacteria[b_recip],
        shard.max_activity_sum_by_bacteria[b_recip],
        shard.pure_activity_sum_by_bacteria[b_recip],
        shard.max_pure_activity_sum_by_bacteria[b_recip],
    ];
    let deferred = [
        shard.activity_sum_by_bacteria[b_deferred],
        shard.max_activity_sum_by_bacteria[b_deferred],
        shard.pure_activity_sum_by_bacteria[b_deferred],
        shard.max_pure_activity_sum_by_bacteria[b_deferred],
    ];
    assert_eq!(
        shard.infections[b_recip].any_mask[record] & (1u64 << mechanism),
        0,
        "fixture requires the HGT mechanism to be absent before the transfer"
    );
    let pre_profile = shard
        .infection_genotypes
        .profile(b_recip, shard.infections[b_recip].profile[record])
        .to_vec();
    let pre_terms = expected_output_terms(&shard, &program, 0, b_recip, syndrome, &pre_profile);
    let scientific_activity =
        expected_scientific_activity(&shard, &program, 0, b_recip, syndrome, &pre_profile);
    assert_eq!(
        staged.map(f64::to_bits),
        pre_terms.map(f64::to_bits),
        "all applied-activity fields must use the pre-HGT activity-stage state"
    );
    assert_eq!(
        shard.infections[b_recip].antibiotic_effect[record].to_bits(),
        scientific_activity.to_bits(),
        "the scientific infection effect must retain unstored precision"
    );
    assert_ne!(
        staged[0].to_bits(),
        scientific_activity.to_bits(),
        "fixture must expose stored output precision versus scientific precision"
    );
    assert!(
        staged.iter().all(|&value| value > 0.0),
        "fixture needs all four applied-stage values to be observable"
    );
    // Official 13e99a3 same-day acquisition: the `!is_infected` arm sets a
    // LOCAL is_infected=true and skips the day's only stored-activity
    // recompute, but the later applied-observation still runs. The stored
    // activity numerator is therefore zero for a fresh slot, while all
    // three denominator fields are emitted from the acquired profile and
    // syndrome at positive levels (rules/mod.rs:6112, 6306-6346, 6567,
    // 2469-2494 at 13e99a3). The v3 deferred arm reproduces exactly that
    // contract; the scientific transition and effect remain deferred to
    // the next day under v3's own ordering.
    let deferred_profile = shard
        .infection_genotypes
        .profile(
            b_deferred,
            shard.infections[b_deferred].profile[deferred_record],
        )
        .to_vec();
    let deferred_terms = expected_output_terms(
        &shard,
        &program,
        0,
        b_deferred,
        deferred_syndrome,
        &deferred_profile,
    );
    let expected_deferred = [0.0, deferred_terms[1], deferred_terms[2], deferred_terms[3]];
    assert!(
        expected_deferred[1] > 0.0 && expected_deferred[2] > 0.0 && expected_deferred[3] > 0.0,
        "fixture needs all three deferred denominator fields independently positive"
    );
    assert_eq!(
        deferred.map(f64::to_bits),
        expected_deferred.map(f64::to_bits),
        "a same-day deferred infection must emit a zero stored numerator \
         with all three denominator fields from the acquired profile"
    );
    // The deferred activity stage only observes: the acquired
    // profile/resistance state used for those denominators must be
    // retained unchanged, and no scientific antibiotic effect may be
    // applied on the acquisition day (official 13e99a3 rules/mod.rs:6112,
    // 6306-6346, 6567, 2469-2494; v3 ordering defers the transition and
    // effect to the next day).
    assert_eq!(
        shard.infections[b_deferred].any_mask[deferred_record],
        1u64 << deferred_mechanism,
        "the deferred stage must not mutate the acquired mechanism state"
    );
    assert_eq!(
        shard.infections[b_deferred].majority_mask[deferred_record],
        1u64 << deferred_mechanism,
        "the deferred stage must not mutate the acquired majority state"
    );
    assert_eq!(
        shard.infections[b_deferred].antibiotic_effect[deferred_record].to_bits(),
        0.0f64.to_bits(),
        "no scientific antibiotic effect may be applied on the acquisition day"
    );
    assert!(resistance_activity_eligible(epoch, 0));
    assert!(!resistance_activity_eligible(epoch, (epoch + 1) as u32));
    assert!(resistance_activity_eligible(epoch + 1, (epoch + 1) as u32));

    // Leg 2: force the recipient transfer exactly as progress_hgt_uniform's
    // accept branch does (hgt_bacteria_state + added_mask + commit_hgt_transfers).
    let mut recipient = shard
        .hgt_bacteria_state(0, b_recip)
        .expect("fixture infection must be visible to the HGT recipient path");
    recipient.added_mask = 1u64 << mechanism;
    shard.hgt_state_scratch.clear();
    shard.hgt_state_scratch.push(recipient);
    shard.commit_hgt_transfers(0);
    assert_ne!(
        shard.infections[b_recip].any_mask[record] & (1u64 << mechanism),
        0,
        "the forced transfer must set the recipient mechanism bit"
    );
    let post_profile = shard
        .infection_genotypes
        .profile(b_recip, shard.infections[b_recip].profile[record])
        .to_vec();
    assert!(
        post_profile[drug] > pre_profile[drug],
        "the transfer must raise resistance for an applied drug"
    );
    let post_terms = expected_output_terms(&shard, &program, 0, b_recip, syndrome, &post_profile);
    assert_ne!(
        post_terms[0].to_bits(),
        staged[0].to_bits(),
        "fixture must expose a post-HGT applied-activity recomputation"
    );
    assert_ne!(
        post_terms[2].to_bits(),
        pre_terms[2].to_bits(),
        "fixture must expose a post-HGT retained-potency recomputation"
    );

    // Remove all exposure state after the applied stage. A final-state scan
    // would now replace every nonzero staged value with zero.
    shard.treatments = TreatmentExposureStore::new(people);
    shard.treatments.rebuild_activity_snapshot();
    let final_terms = expected_output_terms(&shard, &program, 0, b_recip, syndrome, &post_profile);
    assert_eq!(final_terms.map(f64::to_bits), [0.0f64; 4].map(f64::to_bits));
    let retained = [
        shard.activity_sum_by_bacteria[b_recip],
        shard.max_activity_sum_by_bacteria[b_recip],
        shard.pure_activity_sum_by_bacteria[b_recip],
        shard.max_pure_activity_sum_by_bacteria[b_recip],
    ];
    assert_eq!(
        retained.map(f64::to_bits),
        staged.map(f64::to_bits),
        "HGT and later treatment mutation must not reconstruct any activity field"
    );

    // Leg 3: publication retains the one coherent applied-stage snapshot.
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
    let activity_log = shard.daily_summary_exchange.take_activity_log();
    assert_eq!(activity_log.len(), 1);
    let row = activity_log.row(0).expect("one retained activity row");
    assert_eq!(row.epoch(), epoch);
    let applied_fields = [
        DailyActivityField::AppliedActivity,
        DailyActivityField::MaxPossibleAppliedActivity,
        DailyActivityField::AppliedExposurePotencyRetained,
        DailyActivityField::AppliedExposurePotency,
    ];
    for (field, expected) in applied_fields.into_iter().zip(staged) {
        assert_eq!(
            row.value(field, b_recip).to_bits(),
            expected.to_bits(),
            "{field:?} must retain its applied-stage value"
        );
    }
    for (field, expected) in applied_fields.into_iter().zip(expected_deferred) {
        assert_eq!(
            row.value(field, b_deferred).to_bits(),
            expected.to_bits(),
            "{field:?} must retain the adjudicated same-day deferred contribution"
        );
    }
}
