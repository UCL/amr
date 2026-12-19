use super::*;

/// Stop one current drug through the same steps as production cessation.
fn route_test_stop_drug(shard: &mut GenotypeShard, person: usize, drug: usize) {
    if shard.treatments.stop(person, drug).is_some() {
        shard.current_state_drug_stopped(person, drug);
    }
}

/// Commit one tracked day in production order. Freeze the begin-of-day
/// state, then publish, reduce and commit the current stocks.
fn commit_route_test_current_state_day(shard: &mut GenotypeShard, epoch: u64) {
    shard.daily_summary.begin_day(true);

    let _ = publish_route_test_current_state_day(shard, epoch);
}

#[test]
fn progress_births_seeds_regional_current_state_exactly_once() {
    const PEOPLE: usize = 512;
    const FIRST_DAY: u64 = 25_550;
    const SEED: u64 = 0xB17B_0380_0000_0001;

    let mut config = route_test_config(PEOPLE);
    config.initialization = GenotypeEpochInitialization::CurrentDemography { seed: SEED };
    let program = Arc::new(V3ScientificProgram::from_default_store());
    let (mut shard, program) =
        route_test_shard_with_program_and_config(program, config, true, true);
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
    exchange.prepare_log(2);
    shard.daily_summary_exchange = exchange;
    shard.seed_current_state_stocks();

    let person = shard
        .age_days_at_anchor_by_person
        .iter()
        .position(|&age| age < 0)
        .expect("bounded CurrentDemography fixture must contain an unborn person");
    for age in &mut shard.age_days_at_anchor_by_person {
        if *age < 0 {
            *age = -100;
        }
    }
    shard.age_days_at_anchor_by_person[person] = -1;
    shard.hospitalized_at_activation_by_person[person] = 1;
    let drug = program.drug_count() - 1;
    assert_eq!(
        shard.treatments.start(person, drug, FIRST_DAY as u32, 1.0),
        TreatmentStartOutcome::Started
    );
    let region = usize::from(shard.v1_output_region(person));

    shard.age_anchor_day = Some(FIRST_DAY);
    shard.mortality_population.initialize_timeline(FIRST_DAY);
    shard.age_transition_scheduler.initialize(
        FIRST_DAY,
        &shard.age_days_at_anchor_by_person,
        &shard.alive_by_person,
    );
    shard
        .birth_calendar
        .initialize(FIRST_DAY, &shard.age_days_at_anchor_by_person);
    shard.immunodeficiency_scheduler.initialize(
        FIRST_DAY,
        SEED,
        &shard.immunodeficient_by_person,
        &shard.alive_by_person,
        &shard.lifecycle_program,
    );
    shard.travel_population.initialize(FIRST_DAY);

    let layout = crate::engine_v3::daily_summary::DailyCurrentStateSummaryLayout::new(
        program.bacteria_count(),
        program.drug_count(),
    );
    let age_cell = layout
        .field_range(DailyCurrentStateField::LivingByRegionAge)
        .start
        + region * 5;
    let hospital_cell = layout
        .field_range(DailyCurrentStateField::HospitalizedByRegion)
        .start
        + region;
    let regional_drug_cell = layout
        .field_range(DailyCurrentStateField::OnDrugByRegionDrug)
        .start
        + region * program.drug_count()
        + drug;
    let global_drug_cell = layout
        .field_range(DailyCurrentStateField::OnDrugByDrug)
        .start
        + drug;
    let before = shard.daily_summary_exchange.current_state_live_row(0);
    let before = [
        before[age_cell],
        before[hospital_cell],
        before[regional_drug_cell],
        before[global_drug_cell],
    ];

    assert_eq!(shard.progress_births(FIRST_DAY, SEED), 1);
    assert_eq!(shard.alive_by_person[person], 1);
    let after = shard.daily_summary_exchange.current_state_live_row(0);
    assert_eq!(
        [
            after[age_cell],
            after[hospital_cell],
            after[regional_drug_cell],
            after[global_drug_cell],
        ],
        before.map(|count| count + 1)
    );
    assert_eq!(shard.progress_births(FIRST_DAY, SEED), 0);
    let repeated = shard.daily_summary_exchange.current_state_live_row(0);
    assert_eq!(
        [
            repeated[age_cell],
            repeated[hospital_cell],
            repeated[regional_drug_cell],
            repeated[global_drug_cell],
        ],
        before.map(|count| count + 1),
        "the consumed birth event must not seed any stock twice"
    );

    commit_route_test_current_state_day(&mut shard, FIRST_DAY);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).expect("newborn publication row");
    let scan = shard.debug_current_state_stocks(0);
    assert_eq!(row.on_drug_by_region_drug(), scan.on_drug_by_region_drug);
    assert_eq!(row.living_by_region_age(), scan.living_by_region_age);
    assert_eq!(row.hospitalized_by_region(), scan.hospitalized_by_region);
}

fn route_test_stored_positive_mask(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    bacteria: usize,
) -> u64 {
    for mechanism in 0..program.mechanism_count().min(64) {
        let mask = 1u64 << mechanism;
        if program.host_eligible_mechanism_mask(bacteria) & mask == 0 {
            continue;
        }
        let profile = shard
            .infection_genotypes
            .activate_mask(program, bacteria, mask);
        let positive = shard
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria, profile);
        shard.infection_genotypes.deactivate(bacteria, profile);
        if positive {
            return mask;
        }
    }
    panic!("fixture bacterium {bacteria} has no stored-positive canonical mask");
}

fn route_test_transition_b10_profile(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    record: usize,
    next_mask: u64,
) {
    assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
    let old_mask = shard.infections[bacteria].any_mask[record];
    let old_profile = shard.infections[bacteria].profile[record];
    let old_status = shard
        .infection_genotypes
        .profile_has_any_stored_positive(bacteria, old_profile);
    shard
        .infection_mechanism_tracker
        .transition(bacteria, old_mask, next_mask);
    let next_profile = shard.infection_genotypes.transition_mask_with_context(
        program,
        bacteria,
        old_profile,
        next_mask,
        false,
        InfectionProfileContext {
            hospital_acquired: false,
            hospitalized: shard.care_population.is_hospitalized(person),
        },
    );
    shard.infections[bacteria].profile[record] = next_profile;
    shard.infections[bacteria].any_mask[record] = next_mask;
    let next_status = shard
        .infection_genotypes
        .profile_has_any_stored_positive(bacteria, next_profile);
    current_state::b10_record_resistance_status_changed(
        &shard.daily_summary_exchange,
        &mut shard.current_state,
        shard.worker_id,
        person,
        old_status,
        next_status,
    );
}

#[test]
fn current_state_route_stocks_match_official_v1_formulas() {
    // Official v1 `ed0243b4`: S58 counts (person, drug) current-course
    // memberships post-rule; S60 counts (person, bacterium, drug) for
    // above-epsilon records of ALL bacteria while on the drug; S69 counts
    // (person, bacterium) while on any drug; B13 counts distinct persons
    // with a general-clinical-scope above-epsilon infection on any drug.
    let (mut shard, program) = route_test_shard_tracked_current_state(5);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let drug_count = program.drug_count();
    let pair = |bacteria: usize, drug: usize| bacteria * drug_count + drug;

    // Person 0: two reportable infections, two current drugs.
    push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
    push_route_test_infection(&mut shard, &program, 0, klebsiella, 0, 0);
    route_test_start_drug(&mut shard, 0, 0);
    route_test_start_drug(&mut shard, 0, 2);
    // Person 1: non-scope (h_pylori) infection only, one drug.
    push_route_test_infection(&mut shard, &program, 1, h_pylori, 0, 0);
    route_test_start_drug(&mut shard, 1, 1);
    // Person 2: infected but untreated (feeds no family).
    push_route_test_infection(&mut shard, &program, 2, e_coli, 0, 0);
    // Person 3: treated but uninfected (feeds only S58).
    route_test_start_drug(&mut shard, 3, 2);

    commit_route_test_current_state_day(&mut shard, 25_550);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).expect("one committed current-state row");
    assert_eq!(row.epoch(), 25_550);
    let on_drug = row.on_drug_by_drug();
    assert_eq!(on_drug[0], 1, "S58 drug 0: person 0");
    assert_eq!(on_drug[1], 1, "S58 drug 1: person 1");
    assert_eq!(on_drug[2], 2, "S58 drug 2: persons 0 and 3");
    assert_eq!(on_drug.iter().sum::<u64>(), 4, "S58 total memberships");
    let pairs = row.infected_on_drug_by_pair();
    assert_eq!(pairs[pair(e_coli, 0)], 1);
    assert_eq!(pairs[pair(e_coli, 2)], 1);
    assert_eq!(pairs[pair(klebsiella, 0)], 1);
    assert_eq!(pairs[pair(klebsiella, 2)], 1);
    assert_eq!(pairs[pair(h_pylori, 1)], 1, "S60 is not scope-limited");
    assert_eq!(pairs.iter().sum::<u64>(), 5, "S60 total memberships");
    let on_any = row.infected_on_any_drug_by_bacteria();
    assert_eq!(
        on_any[e_coli], 1,
        "S69 e_coli: person 0 only (person 2 untreated)"
    );
    assert_eq!(on_any[klebsiella], 1);
    assert_eq!(on_any[h_pylori], 1, "S69 is not scope-limited");
    assert_eq!(on_any.iter().sum::<u64>(), 3);
    assert_eq!(
        row.infected_and_on_drug_people(),
        1,
        "B13: only person 0 (person 1 is non-scope, person 2 untreated)"
    );
}

#[test]
fn syndrome_seed_covers_all_bacteria_and_canonical_invalid_skip() {
    let people = 2;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    assert_eq!(program.bacteria_count(), 42);
    for bacteria in 0..program.bacteria_count() {
        push_route_test_infection_with_syndrome(
            &mut shard,
            &program,
            0,
            bacteria,
            0,
            (bacteria % 10 + 1) as u8,
            0,
        );
    }
    // The lower invalid record is skipped; the next canonical bacterium
    // supplies person 1's S81 syndrome.
    push_route_test_infection_with_syndrome(&mut shard, &program, 1, 0, 0, 0, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 1, 1, 0, 7, 0);

    let exchange = Arc::new(DailySummaryExchange::new(
        1,
        DailySummaryLayout::new(program.bacteria_count()),
        false,
        false,
        false,
        false,
        false,
        false,
        program.drug_count(),
        true,
        true,
    ));
    exchange.prepare_log(1);
    shard.daily_summary_exchange = exchange;
    shard.seed_current_state_stocks();
    commit_route_test_current_state_day(&mut shard, 25_550);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).unwrap();
    let oracle = shard.debug_current_state_stocks(0);
    assert_eq!(
        row.infected_people_by_syndrome(),
        oracle.infected_people_by_syndrome
    );
    assert_eq!(
        row.infections_by_bacteria_syndrome(),
        oracle.infections_by_bacteria_syndrome
    );
    assert_eq!(row.infected_people_by_syndrome()[0], 1);
    assert_eq!(row.infected_people_by_syndrome()[6], 1);
    assert_eq!(row.infected_people_by_syndrome().iter().sum::<u64>(), 2);
    assert_eq!(
        row.infections_by_bacteria_syndrome().iter().sum::<u64>(),
        43
    );
    for bacteria in 0..program.bacteria_count() {
        let syndrome = bacteria % 10;
        assert_eq!(
            row.infections_by_bacteria_syndrome()[bacteria * 10 + syndrome],
            1,
            "S83 bacterium {bacteria}"
        );
    }
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    assert_eq!(
        row.infections_by_bacteria_syndrome()[h_pylori * 10 + h_pylori % 10],
        1,
        "H. pylori participates in S83"
    );
    assert_eq!(shard.current_state.primary_syndrome(0), 1);
    assert_eq!(shard.current_state.primary_syndrome(1), 7);
}

#[test]
fn syndrome_stocks_follow_activation_eps_clearance_replacement_and_death() {
    let assert_s81_scratch_boundary = |shard: &GenotypeShard, expected_len_high_water: usize| {
        let (len, resident_bytes, len_high_water, capacity_high_water_bytes) =
            shard.syndrome_primary_transition_scratch_memory_for_test();
        assert_eq!(len, 0, "transient S81 scratch must drain per bacterium");
        assert_eq!(len_high_water, expected_len_high_water);
        assert_eq!(
            resident_bytes, capacity_high_water_bytes,
            "the retained capacity is the exact resident high-water allocation"
        );
        assert!(
            resident_bytes >= len_high_water * std::mem::size_of::<u64>(),
            "resident capacity must cover the logical transition high-water"
        );
    };
    let (mut shard, program) = route_test_shard_tracked_current_state(4);
    let b0 = 0usize;
    let b1 = 1usize;
    let b2 = 2usize;
    let b3 = 3usize;
    let b4 = 4usize;
    let b5 = 5usize;
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");

    push_route_test_infection_with_syndrome(&mut shard, &program, 0, b0, 0, 0, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 0, b2, 0, 4, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 0, b4, 0, 9, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 1, b1, 0, 5, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 1, b3, 0, 5, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 2, h_pylori, 0, 10, 0);
    push_route_test_infection_with_syndrome(&mut shard, &program, 3, b5, 0, 3, 0);
    shard.seed_infection_context_stocks();
    assert_s81_scratch_boundary(&shard, 0);

    assert_eq!(shard.current_state.primary_syndrome(0), 4);
    assert_eq!(shard.current_state.primary_syndrome(1), 5);
    let initial = shard.debug_current_state_stocks(0);
    assert_eq!(initial.infected_people_by_syndrome[4 - 1], 1);
    assert_eq!(initial.infected_people_by_syndrome[5 - 1], 1);
    assert_eq!(initial.infections_by_bacteria_syndrome[b1 * 10 + 5 - 1], 1);
    assert_eq!(initial.infections_by_bacteria_syndrome[b3 * 10 + 5 - 1], 1);

    // A newly activated lower canonical bacterium becomes primary even
    // though its link is already present at the ordinary activation hook.
    let lower = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b1, 0, 2, 0);
    assert_eq!(shard.current_state.primary_syndrome(0), 2);

    // Strict EPS down-cross excludes the still-linked record and switches
    // to the next valid canonical infection; one ULP above reverses it.
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.infections[b1].level[lower] = INFECTION_EPS * 2.0;
    shard.infections[b1].baseline_change[lower] = -INFECTION_EPS;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_551, 0x5371_0001);
    assert_s81_scratch_boundary(&shard, 1);
    assert_eq!(
        shard.infections[b1].level[lower].to_bits(),
        INFECTION_EPS.to_bits()
    );
    assert_eq!(shard.current_state.primary_syndrome(0), 4);
    assert_eq!(
        shard
            .debug_current_state_stocks(0)
            .infections_by_bacteria_syndrome[b1 * 10 + 2 - 1],
        0
    );
    let above = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    shard.infections[b1].baseline_change[lower] = above - INFECTION_EPS;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_552, 0x5371_0002);
    assert_s81_scratch_boundary(&shard, 1);
    assert_eq!(shard.infections[b1].level[lower].to_bits(), above.to_bits());
    shard.infections[b1].baseline_change[lower] = 0.0;
    assert_eq!(shard.current_state.primary_syndrome(0), 2);

    // Ordinary physical clearance removes the canonical lower record.
    for infection in &mut shard.infections {
        infection.clearance_base_log_odds.fill(f64::NEG_INFINITY);
    }
    shard.infections[b1].clearance_base_log_odds[lower] = f64::INFINITY;
    shard.immune_clearance = true;
    shard.steady_state_clearance_replacement = false;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_553, 0x5371_0003);
    assert_s81_scratch_boundary(&shard, 1);
    assert!(shard.person_infections.find_bacteria(0, b1).is_none());
    assert_eq!(shard.current_state.primary_syndrome(0), 4);

    // Steady-state replacement activates before its new link is inserted;
    // the explicit transition override must nevertheless preserve S81/S83.
    for infection in &mut shard.infections {
        infection.clearance_base_log_odds.fill(f64::NEG_INFINITY);
    }
    let before = shard.debug_current_state_stocks(0);
    let replacement_target = shard.person_infections.find_bacteria(3, b5).unwrap().record as usize;
    shard.infections[b5].clearance_base_log_odds[replacement_target] = f64::INFINITY;
    shard.steady_state_clearance_replacement = true;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_554, 0x5371_0004);
    assert_s81_scratch_boundary(&shard, 2);
    assert!(shard.person_infections.find_bacteria(3, b5).is_some());
    assert_eq!(shard.current_state.primary_syndrome(3), 3);
    assert_eq!(shard.debug_current_state_stocks(0), before);

    shard.kill_person(2, 25_555, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    assert_s81_scratch_boundary(&shard, 2);
    assert_eq!(shard.current_state.primary_syndrome(2), 0);
    let final_scan = shard.debug_current_state_stocks(0);
    assert_eq!(
        final_scan.infections_by_bacteria_syndrome[h_pylori * 10 + 10 - 1],
        0
    );
    commit_route_test_current_state_day(&mut shard, 25_555);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).unwrap();
    assert_eq!(
        row.infected_people_by_syndrome(),
        final_scan.infected_people_by_syndrome
    );
    assert_eq!(
        row.infections_by_bacteria_syndrome(),
        final_scan.infections_by_bacteria_syndrome
    );
}

#[test]
fn b10_routes_cover_stored_profiles_eps_retirement_replacement_and_death() {
    let (mut shard, program) = route_test_shard_tracked_current_state(4);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let e_mask = route_test_stored_positive_mask(&mut shard, &program, e_coli);
    let h_mask = route_test_stored_positive_mask(&mut shard, &program, h_pylori);

    let _p0_e = push_route_test_infection(&mut shard, &program, 0, e_coli, e_mask, 0);
    let _p0_h = push_route_test_infection(&mut shard, &program, 0, h_pylori, h_mask, 0);
    let _p1_h = push_route_test_infection(&mut shard, &program, 1, h_pylori, h_mask, 0);
    let p2_e = push_route_test_infection(&mut shard, &program, 2, e_coli, 0, 0);
    let p3_e = push_route_test_infection(&mut shard, &program, 3, e_coli, e_mask, 0);
    // The hand-built records were added after shard construction. Seed
    // the independently maintained context stocks once before any
    // canonical EPS crossing or retirement route can decrement them.
    shard.seed_infection_context_stocks();
    assert_eq!(shard.current_state.resistant_infections(0), 2);
    assert_eq!(shard.current_state.resistant_infections(1), 1);
    assert_eq!(shard.current_state.resistant_infections(2), 0);
    assert_eq!(shard.current_state.resistant_infections(3), 1);

    commit_route_test_current_state_day(&mut shard, 25_550);
    let log = shard.daily_summary_exchange.take_current_state_log();
    assert_eq!(
        log.row(0).unwrap().with_resistance_people(),
        3,
        "B10 is distinct-person and includes H. pylori"
    );

    // Exact stored-profile transitions in both directions. The profile
    // table transition is real; the B10 hook observes only the old/new
    // stored-u16 predicate, never raw mask presence.
    route_test_transition_b10_profile(&mut shard, &program, 2, e_coli, p2_e, e_mask);
    assert_eq!(shard.current_state.resistant_infections(2), 1);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        4
    );
    route_test_transition_b10_profile(&mut shard, &program, 2, e_coli, p2_e, 0);
    assert_eq!(shard.current_state.resistant_infections(2), 0);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        3
    );

    // Strict threshold: exact EPS leaves membership; one ULP above
    // re-enters it with the same stored profile.
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    // Put the live record at an exactly representable point immediately
    // above the boundary before exercising the canonical progression
    // route.  Subtracting from the fixture's 1.0 would lose several ULPs
    // to cancellation and would not actually land on exact EPS.
    shard.infections[e_coli].level[p3_e] = INFECTION_EPS * 2.0;
    shard.infections[e_coli].baseline_change[p3_e] = -INFECTION_EPS;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_551, 0xB10_0001);
    assert_eq!(
        shard.infections[e_coli].level[p3_e].to_bits(),
        INFECTION_EPS.to_bits()
    );
    assert_eq!(shard.current_state.resistant_infections(3), 0);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        2
    );
    let above = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    shard.infections[e_coli].baseline_change[p3_e] = above - INFECTION_EPS;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_552, 0xB10_0002);
    assert_eq!(
        shard.infections[e_coli].level[p3_e].to_bits(),
        above.to_bits()
    );
    shard.infections[e_coli].baseline_change[p3_e] = 0.0;
    assert_eq!(shard.current_state.resistant_infections(3), 1);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        3
    );

    shard.kill_person(1, 25_553, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        2
    );

    // Certain immune clearance with replacement removes and re-adds the
    // same person's resistant membership without a transient published
    // change. Plain clearance then removes it.
    let p3_record = shard
        .person_infections
        .find_bacteria(3, e_coli)
        .unwrap()
        .record as usize;
    shard.infections[e_coli].clearance_base_log_odds[p3_record] = f64::INFINITY;
    shard.immune_clearance = true;
    shard.steady_state_clearance_replacement = true;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_554, 0xB10_0003);
    assert_eq!(shard.current_state.resistant_infections(3), 1);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        2
    );

    let replacement = shard
        .person_infections
        .find_bacteria(3, e_coli)
        .unwrap()
        .record as usize;
    shard.infections[e_coli].clearance_base_log_odds[replacement] = f64::INFINITY;
    shard.steady_state_clearance_replacement = false;
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(25_555, 0xB10_0004);
    assert!(shard.person_infections.find_bacteria(3, e_coli).is_none());
    assert_eq!(shard.current_state.resistant_infections(3), 0);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        1
    );

    // Person 0 owns two qualifying records but only one membership;
    // canonical death retirement removes both and decrements once at the
    // final per-person reference boundary.
    shard.kill_person(0, 25_556, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    assert_eq!(shard.current_state.resistant_infections(0), 0);
    assert_eq!(
        shard.debug_current_state_stocks(0).with_resistance_people,
        0
    );
    commit_route_test_current_state_day(&mut shard, 25_556);
    let log = shard.daily_summary_exchange.take_current_state_log();
    assert_eq!(log.row(0).unwrap().with_resistance_people(), 0);
}

#[test]
fn current_state_route_transitions_and_timing_are_exact() {
    let (mut shard, program) = route_test_shard_tracked_current_state(3);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let drug_count = program.drug_count();
    let pair = |bacteria: usize, drug: usize| bacteria * drug_count + drug;

    push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
    route_test_start_drug(&mut shard, 0, 1);

    // Day 0 freeze/publish/commit.
    commit_route_test_current_state_day(&mut shard, 25_550);
    // Same-day switch during day 1: stop drug 1, start drug 3.
    route_test_stop_drug(&mut shard, 0, 1);
    route_test_start_drug(&mut shard, 0, 3);
    // Person 1 acquires and starts a drug during day 1. All three
    // post-rule stocks must include the surviving new membership.
    shard.daily_summary.begin_day(true);

    push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 0);
    route_test_start_drug(&mut shard, 1, 0);
    shard.daily_summary_exchange.publish(
        shard.worker_id,
        25_551,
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
    shard.daily_summary_exchange.commit(25_551);

    let log = shard.daily_summary_exchange.take_current_state_log();
    let day0 = log.row(0).unwrap();
    assert_eq!(day0.on_drug_by_drug()[1], 1);
    assert_eq!(day0.infected_on_drug_by_pair()[pair(e_coli, 1)], 1);
    assert_eq!(day0.infected_on_any_drug_by_bacteria()[e_coli], 1);
    assert_eq!(day0.infected_and_on_drug_people(), 1);
    let day1 = log.row(1).unwrap();
    // Post-rule planes: the switch and the post-freeze start are visible.
    assert_eq!(day1.on_drug_by_drug()[1], 0, "switched away from drug 1");
    assert_eq!(day1.on_drug_by_drug()[3], 1);
    assert_eq!(
        day1.on_drug_by_drug()[0],
        1,
        "post-freeze start is post-rule"
    );
    assert_eq!(day1.infected_on_drug_by_pair()[pair(e_coli, 3)], 1);
    assert_eq!(day1.infected_on_drug_by_pair()[pair(e_coli, 0)], 1);
    assert_eq!(day1.infected_and_on_drug_people(), 2);
    // S69 includes the same-day acquisition and treatment start.
    assert_eq!(
        day1.infected_on_any_drug_by_bacteria()[e_coli],
        2,
        "S69 includes both same-day surviving memberships"
    );

    // Next day: the freeze captures person 1.
    commit_route_test_current_state_day(&mut shard, 25_552);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let day2 = log.row(0).unwrap();
    assert_eq!(day2.infected_on_any_drug_by_bacteria()[e_coli], 2);

    // Person 0 dies during day 3. Every post-rule stock, including S69,
    // loses its memberships on this row. The
    // fixture pushes never maintained the infection-context stocks, so
    // establish them canonically before the kill retires records through
    // the context-stock path.
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);

    shard.kill_person(0, 25_553, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    shard.daily_summary_exchange.publish(
        shard.worker_id,
        25_553,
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
    shard.daily_summary_exchange.commit(25_553);
    let log = shard.daily_summary_exchange.take_current_state_log();
    let day3 = log.row(0).unwrap();
    assert_eq!(day3.on_drug_by_drug()[3], 0, "dead person's S58 removed");
    assert_eq!(day3.on_drug_by_drug()[0], 1, "person 1 unaffected");
    assert_eq!(
        day3.infected_on_drug_by_pair()[pair(e_coli, 3)],
        0,
        "dead person's S60 removed"
    );
    assert_eq!(day3.infected_and_on_drug_people(), 1, "person 1 remains");
    assert_eq!(
        day3.infected_on_any_drug_by_bacteria()[e_coli],
        1,
        "S69 excludes the same-day death"
    );
    commit_route_test_current_state_day(&mut shard, 25_554);
    let log = shard.daily_summary_exchange.take_current_state_log();
    assert_eq!(
        log.row(0).unwrap().infected_on_any_drug_by_bacteria()[e_coli],
        1,
        "the next freeze reflects the death"
    );
}

#[test]
fn s67_route_plane_uses_start_care_and_post_rule_u16_quantization() {
    let (mut shard, program) = route_test_shard_tracked_current_state(2);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let drug_count = program.drug_count();
    // A mask with exactly one mechanism so the expected profile is easy
    // to derive from the table itself.
    let mechanism = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let mask = 1u64 << mechanism;
    let record0 = push_route_test_infection(&mut shard, &program, 0, e_coli, mask, 0);
    let record1 = push_route_test_infection(&mut shard, &program, 1, e_coli, mask, 0);
    let profile0 = shard.infections[e_coli].profile[record0];
    let profile1 = shard.infections[e_coli].profile[record1];
    assert_eq!(profile0, profile1, "same mask interns the same profile");
    let expected_profile: Vec<u64> = shard
        .infection_genotypes
        .profile(e_coli, profile0)
        .iter()
        .map(|&value| u64::from(current_v1_resistance_numerator(value)))
        .collect();
    assert!(
        expected_profile.iter().any(|&value| value > 0),
        "the fixture mask must carry a resistant lane"
    );

    // Day 0: both community -> the S67 plane is zero even though the
    // records are above-epsilon and resistant.
    shard.capture_pre_rule_calibration_snapshot();
    shard.capture_post_rule_regional_resistance_snapshot();
    shard.summary_exchange.publish(
        shard.worker_id,
        &shard.infection_summary,
        &shard.microbiome_summary,
    );
    shard.summary_exchange.reduce(0);
    shard.summary_exchange.commit(25_550);
    // Admit person 1 after the day-0 snapshot and before day 1's start.
    assert!(shard.care_population.admit(1, 25_550));
    shard.set_person_infection_hospitalized(1, true);
    shard.capture_pre_rule_calibration_snapshot();
    shard.capture_post_rule_regional_resistance_snapshot();
    shard.summary_exchange.publish(
        shard.worker_id,
        &shard.infection_summary,
        &shard.microbiome_summary,
    );
    shard.summary_exchange.reduce(0);
    shard.summary_exchange.commit(25_551);

    let log = shard.summary_exchange.take_log();
    let day0 = log.row(0).unwrap();
    assert!(
        day0.hospitalized_sum_q_by_pair().iter().all(|&v| v == 0),
        "community records never feed the S67 plane"
    );
    let day1 = log.row(1).unwrap();
    for (drug, &expected) in expected_profile.iter().enumerate() {
        let cell = e_coli * drug_count + drug;
        assert_eq!(
            day1.hospitalized_sum_q_by_pair()[cell],
            expected,
            "S67 cell ({e_coli}, {drug}) must equal the exact u16-grid stored any_r numerator"
        );
        // The single external-boundary conversion matches the v1 loaded
        // value for that numerator.
        assert_eq!(
            day1.hospitalized_sum(e_coli, drug).to_bits(),
            (expected as f64 / u16::MAX as f64).to_bits()
        );
    }
    // Current-location plane, not acquisition context: the fixture
    // records are community-ACQUIRED, so the acquisition plane stays
    // empty while the hospitalized plane carries the sum.
    assert!(
        day1.hospital_acquired_sum_by_pair()
            .iter()
            .all(|&v| v == 0.0),
        "community-acquired records must not leak into the acquisition plane"
    );
    assert!(
        day1.hospitalized_sum_q_by_pair().iter().any(|&v| v != 0),
        "the admitted person's record feeds the current-location plane"
    );

    // Discharge before the following day's start removes that care tag.
    assert!(shard
        .care_population
        .discharge(1, shard.age_days_at_anchor_by_person[1]));
    shard.set_person_infection_hospitalized(1, false);
    shard.capture_pre_rule_calibration_snapshot();
    shard.capture_post_rule_regional_resistance_snapshot();
    shard.summary_exchange.publish(
        shard.worker_id,
        &shard.infection_summary,
        &shard.microbiome_summary,
    );
    shard.summary_exchange.reduce(0);
    shard.summary_exchange.commit(25_552);
    let log = shard.summary_exchange.take_log();
    let day2 = log.row(0).unwrap();
    assert!(
        day2.hospitalized_sum_q_by_pair().iter().all(|&v| v == 0),
        "discharge removes the S67 contribution"
    );
}

#[test]
fn s67_required_plane_is_retained_when_optional_context_is_disabled() {
    // S67 follows the base resistance-output requirement independently
    // of the contextual switches. With both switches off and base
    // persistence on, a current hospital record must still produce a
    // full-width, nonzero S67 plane. The optional context slices stay
    // absent.
    let (mut shard, program) = route_test_shard_tracked_current_state(1);
    let summary_exchange = Arc::new(SummaryExchange::new(
        1,
        program.bacteria_count(),
        program.drug_count(),
        program.mechanism_count(),
        false,
        true,  // persist_resistance_summary (base requirement retained)
        false, // collect_contextual_resistance
        false, // persist_contextual_resistance
        true,  // collect_genotype_detail (fixture table already detailed)
        true,  // persist_genotype_detail
    ));
    summary_exchange.prepare_log(4);
    shard.summary_exchange = summary_exchange;
    // Mirror the production construction wiring for the new exchange.
    shard
        .infection_genotypes
        .set_infection_context_tracking(false);
    shard
        .infection_genotypes
        .set_hospitalized_sum_tracking(true);

    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let mechanism = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let mask = 1u64 << mechanism;
    let record = push_route_test_infection(&mut shard, &program, 0, e_coli, mask, 0);
    let profile = shard.infections[e_coli].profile[record];
    let expected: Vec<u64> = shard
        .infection_genotypes
        .profile(e_coli, profile)
        .iter()
        .map(|&value| u64::from(current_v1_resistance_numerator(value)))
        .collect();
    assert!(expected.iter().any(|&q| q > 0));
    assert!(shard.care_population.admit(0, 25_550));
    shard.set_person_infection_hospitalized(0, true);

    shard.capture_pre_rule_calibration_snapshot();
    shard.capture_post_rule_regional_resistance_snapshot();
    shard.summary_exchange.publish(
        shard.worker_id,
        &shard.infection_summary,
        &shard.microbiome_summary,
    );
    shard.summary_exchange.reduce(0);
    shard.summary_exchange.commit(25_550);
    let log = shard.summary_exchange.take_log();
    let row = log.row(0).unwrap();
    let pair_count = program.bacteria_count() * program.drug_count();
    assert_eq!(
        row.hospitalized_sum_q_by_pair().len(),
        pair_count,
        "the required S67 plane is retained full-width"
    );
    assert!(
        row.hospital_acquired_sum_by_pair().is_empty(),
        "optional acquisition plane absent when contextual switches are off"
    );
    assert!(
        row.hospitalized_positive_by_pair().is_empty(),
        "optional hospitalized-positive plane absent when contextual switches are off"
    );
    let base = e_coli * program.drug_count();
    assert_eq!(
        &row.hospitalized_sum_q_by_pair()[base..base + program.drug_count()],
        expected.as_slice(),
        "the known current-hospital record keeps its exact S67 numerators"
    );
}

// S19 and S20 count infection days with applied exposure.

/// Start one current drug at an explicit residual level. As in
/// production, only a 0->1 transition triggers the reducer hook.
fn route_test_start_drug_level(shard: &mut GenotypeShard, person: usize, drug: usize, level: f64) {
    let prior_mask = shard.treatments.current_mask(person);
    if shard.treatments.start(person, drug, 25_550, level) == TreatmentStartOutcome::Started {
        shard.current_state_drug_started(person, drug, prior_mask);
    }
}

/// Run the start-of-day steps, freezes and applied-activity traversal
/// in production order, stopping before publication.
fn begin_freeze_apply(shard: &mut GenotypeShard, epoch: u64, seed: u64) {
    shard.daily_summary.begin_day(true);

    shard.apply_activity(epoch, seed);
}

/// Commit one day with applied activity between the begin-of-day freeze
/// and publication, as in production.
fn run_route_test_activity_day(shard: &mut GenotypeShard, epoch: u64, seed: u64) {
    begin_freeze_apply(shard, epoch, seed);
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
}

/// Recompute both counters from slab records using the same within-day
/// eligibility and exposure rules. Express the official stored-precision
/// arithmetic independently so a bug in the production projection cannot
/// also determine the expected values.
fn expected_applied_exposure_counts(
    shard: &GenotypeShard,
    program: &V3ScientificProgram,
    timestep: u64,
) -> (Vec<u64>, Vec<u64>) {
    let mut s19 = vec![0u64; program.bacteria_count()];
    let mut s20 = vec![0u64; program.bacteria_count()];
    let mrl = program.max_resistance_level();
    for (bacteria, infection) in shard.infections.iter().enumerate() {
        for record in 0..infection.len() {
            if infection.level[record] <= INFECTION_EPS {
                continue;
            }
            let person = infection.person[record] as usize;
            let mut exposures = shard
                .treatments
                .activity_exposures_for_person(person)
                .to_vec();
            exposures.retain(|exposure| exposure.level > 0.0);
            if exposures.is_empty() {
                continue;
            }
            s19[bacteria] += 1;
            if !resistance_activity_eligible(
                timestep,
                infection.resistance_activity_eligible_day[record],
            ) {
                // Deferred same-day record: zero stored numerator.
                continue;
            }
            let syndrome_idx = infection.syndrome[record] as usize;
            let profile = shard
                .infection_genotypes
                .profile(bacteria, infection.profile[record]);
            let mut best = 0.0f64;
            for exposure in exposures {
                let drug = exposure.drug as usize;
                let potency = program.pair_potency()[program.pair_index(bacteria, drug)];
                let penetration =
                    program.syndrome_drug_penetration()[syndrome_idx * program.drug_count() + drug];
                let stored_any_r = current_v1_bounded_resistance(profile[drug]);
                let normalized_any_r = if mrl > 0.0 { stored_any_r / mrl } else { 0.0 };
                let susceptible_fraction = (1.0 - normalized_any_r).clamp(0.0, 1.0);
                let effective_drug_level = exposure.level * penetration;
                best = best.max(
                    half::f16::from_f64(potency * effective_drug_level * susceptible_fraction)
                        .to_f64(),
                );
            }
            if best >= EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD {
                s20[bacteria] += 1;
            }
        }
    }
    (s19, s20)
}

/// Choose the (bacterium, drug) pair with maximum potency*penetration
/// and return both factors for the level calculation. This keeps levels
/// near the threshold in the ordinary model range. Inflating them would
/// increase the activity-stage emergence rate. Use syndrome 0 to match
/// `push_route_test_infection`.
fn pick_exposure_fixture(
    program: &V3ScientificProgram,
    bacteria: usize,
    exclude_drug: Option<usize>,
) -> (usize, f64, f64) {
    let potency = program.pair_potency();
    let penetration = program.syndrome_drug_penetration();
    (0..program.drug_count())
        .filter(|&drug| Some(drug) != exclude_drug)
        .filter_map(|drug| {
            let p = potency[program.pair_index(bacteria, drug)];
            let pen = penetration[drug];
            (p > 0.0 && pen > 0.0).then_some((drug, p, pen))
        })
        .max_by(|(_, p1, pen1), (_, p2, pen2)| {
            (p1 * pen1)
                .partial_cmp(&(p2 * pen2))
                .expect("potency*penetration is finite")
        })
        .expect("fixture needs a potent, penetrating drug for the bacterium")
}

#[test]
fn applied_exposure_counters_match_official_v1_contract() {
    let epoch = 25_550u64;
    // The applied-activity stage can stochastically emerge resistance
    // (official v1 order: projection before observation), which would
    // shift the stored-activity bands below. The counter contract must
    // hold under the exact staged state, so each attempt runs the stage
    // under a candidate seed and is accepted only when no emergence
    // moved any fixture record out of its intended band; the search is
    // deterministic and the oracle is always compared exactly.
    let mut accepted = None;
    for attempt in 0..256u64 {
        let seed = 0x5199_2026_0803u64.wrapping_add(attempt);
        let (mut shard, program) = route_test_shard_tracked_current_state(10);
        let e_coli = route_test_bacteria_idx("escherichia_coli");
        let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
        let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
        let (drug_a, potency_a, pen_a) = pick_exposure_fixture(&program, e_coli, None);
        let (drug_b, potency_b, pen_b) = pick_exposure_fixture(&program, e_coli, Some(drug_a));
        let level = |potency: f64, pen: f64, target: f64| target / (potency * pen);

        // Person 0: no infection, positive exposure -> contributes nothing.
        route_test_start_drug_level(&mut shard, 0, drug_a, 0.9);
        // Person 1: e_coli infection, no drugs -> contributes nothing.
        push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 0);
        // Person 2: e_coli, one exposure with stored activity below 0.5.
        push_route_test_infection(&mut shard, &program, 2, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 2, drug_a, level(potency_a, pen_a, 0.25));
        // Person 3: e_coli, two exposures, each below 0.5 (sum above it):
        // S19 stays one per infection and S20 uses the max, never the sum.
        push_route_test_infection(&mut shard, &program, 3, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 3, drug_a, level(potency_a, pen_a, 0.3));
        route_test_start_drug_level(&mut shard, 3, drug_b, level(potency_b, pen_b, 0.3));
        // Person 4: e_coli, one exposure at exactly 0.5 in stored f16
        // precision -> the inclusive threshold counts it.
        push_route_test_infection(&mut shard, &program, 4, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 4, drug_a, level(potency_a, pen_a, 0.5));
        // Persons 5/6: immediately below (0.5 - 2^-12, the largest f16
        // below 0.5) and immediately above (0.5 + 2^-11).
        push_route_test_infection(&mut shard, &program, 5, e_coli, 0, 0);
        route_test_start_drug_level(
            &mut shard,
            5,
            drug_a,
            level(potency_a, pen_a, 2047.0 / 4096.0),
        );
        push_route_test_infection(&mut shard, &program, 6, e_coli, 0, 0);
        route_test_start_drug_level(
            &mut shard,
            6,
            drug_a,
            level(potency_a, pen_a, 2049.0 / 4096.0),
        );
        // Person 7: h_pylori (outside the clinical reporting scope)
        // still participates in S19/S20.
        let (drug_h, potency_h, pen_h) = pick_exposure_fixture(&program, h_pylori, None);
        push_route_test_infection(&mut shard, &program, 7, h_pylori, 0, 0);
        route_test_start_drug_level(&mut shard, 7, drug_h, level(potency_h, pen_h, 0.6));
        // Person 8: klebsiella exactly at INFECTION_EPS (not counted);
        // person 9: klebsiella above it (counted). The at-EPS record
        // demotes its profile to the retained class, exactly as the
        // production down-crossing does (active-class references belong
        // to above-epsilon records only).
        let (drug_k, potency_k, pen_k) = pick_exposure_fixture(&program, klebsiella, None);
        let at_eps = push_route_test_infection(&mut shard, &program, 8, klebsiella, 0, 0);
        route_test_start_drug_level(&mut shard, 8, drug_k, level(potency_k, pen_k, 0.6));
        shard.infections[klebsiella].level[at_eps] = INFECTION_EPS;
        shard.infection_genotypes.demote_active_to_retained(
            klebsiella,
            shard.infections[klebsiella].profile[at_eps],
            InfectionProfileContext {
                hospital_acquired: false,
                hospitalized: shard.care_population.is_hospitalized(8),
            },
        );
        push_route_test_infection(&mut shard, &program, 9, klebsiella, 0, 0);
        route_test_start_drug_level(&mut shard, 9, drug_k, level(potency_k, pen_k, 0.6));
        shard.treatments.rebuild_activity_snapshot();
        // Production-faithful stock seeding: the fixture replaced the
        // exchange after construction, so establish the infection-context
        // stocks from the fixture state before any day runs.
        shard.seed_infection_context_stocks();

        run_route_test_activity_day(&mut shard, epoch, seed);
        let (s19, s20) = expected_applied_exposure_counts(&shard, &program, epoch);
        if s19[e_coli] == 5
            && s20[e_coli] == 2
            && s19[h_pylori] == 1
            && s20[h_pylori] == 1
            && s19[klebsiella] == 1
            && s20[klebsiella] == 1
        {
            accepted = Some((shard, s19, s20));
            break;
        }
    }
    let (shard, expected_s19, expected_s20) =
        accepted.expect("no quiet activity-stage seed found in 256 attempts");
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).unwrap();
    assert_eq!(row.exposed_infection_days(), expected_s19.as_slice());
    assert_eq!(
        row.effective_exposed_infection_days(),
        expected_s20.as_slice(),
        "the per-record bookkeeping must equal the independent scan oracle"
    );
    // Exact case expectations (non-vacuous matrix rows).
    assert_eq!(expected_s19[e_coli], 5, "persons 2,3,4,5,6; person 3 once");
    assert_eq!(
        expected_s20[e_coli], 2,
        "only the at-0.5 and above-0.5 stored maxima count"
    );
    assert_eq!(expected_s19[h_pylori], 1, "h_pylori participates");
    assert_eq!(expected_s20[h_pylori], 1);
    assert_eq!(
        expected_s19[klebsiella], 1,
        "strictly-above-EPS membership only"
    );
    assert_eq!(
        expected_s19.iter().sum::<u64>(),
        7,
        "no exposure/no infection contribute nothing"
    );
}

#[test]
fn applied_exposure_counters_zero_level_decay_tail_and_deferred_day() {
    let epoch = 25_550u64;
    // Same deterministic quiet-seed structure as the matrix test: an
    // attempt is accepted only when no activity-stage emergence moved a
    // fixture record out of its intended band on either day.
    let mut accepted = None;
    for attempt in 0..256u64 {
        let seed = 0x5199_2026_0804u64.wrapping_add(attempt);
        let (mut shard, program) = route_test_shard_tracked_current_state(4);
        let e_coli = route_test_bacteria_idx("escherichia_coli");
        let (drug_a, potency_a, pen_a) = pick_exposure_fixture(&program, e_coli, None);
        let level = |potency: f64, pen: f64, target: f64| target / (potency * pen);

        // Person 0: a CURRENT course with zero residual level does not count.
        push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 0, drug_a, 0.0);
        // Person 1: a STOPPED course with a positive decay tail counts.
        push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 1, drug_a, level(potency_a, pen_a, 0.8));
        route_test_stop_drug(&mut shard, 1, drug_a);
        assert_eq!(
            shard.treatments.current_mask(1),
            0,
            "person 1's course is stopped (no current membership)"
        );
        // Person 2: same-day fresh deferred record under positive
        // exposure: S19=1 with a zero stored numerator, so S20=0 today.
        push_route_test_infection(&mut shard, &program, 2, e_coli, 0, (epoch + 1) as u32);
        route_test_start_drug_level(&mut shard, 2, drug_a, level(potency_a, pen_a, 0.8));
        // Person 3: deferred record withOUT positive exposure -> no S19.
        push_route_test_infection(&mut shard, &program, 3, e_coli, 0, (epoch + 1) as u32);
        shard.treatments.rebuild_activity_snapshot();
        assert!(
            shard
                .treatments
                .activity_exposures_for_person(1)
                .iter()
                .any(|exposure| exposure.level > 0.0),
            "the stopped course must remain on the activity frontier with its decay tail"
        );
        assert!(
            shard.treatments.activity_exposures_for_person(0).is_empty()
                || shard
                    .treatments
                    .activity_exposures_for_person(0)
                    .iter()
                    .all(|exposure| exposure.level <= 0.0),
            "person 0's zero-level course contributes no positive exposure"
        );
        shard.seed_infection_context_stocks();

        run_route_test_activity_day(&mut shard, epoch, seed);
        let (day1_s19, day1_s20) = expected_applied_exposure_counts(&shard, &program, epoch);
        // The next day the deferred records become eligible and use
        // their stored activity normally (person 2 computes its
        // numerator).
        run_route_test_activity_day(&mut shard, epoch + 1, seed);
        let (day2_s19, day2_s20) = expected_applied_exposure_counts(&shard, &program, epoch + 1);
        if day1_s19[e_coli] == 2
            && day1_s20[e_coli] == 1
            && day2_s19[e_coli] == 2
            && day2_s20[e_coli] == 2
        {
            accepted = Some((shard, day1_s19, day1_s20, day2_s19, day2_s20));
            break;
        }
    }
    let (shard, day1_s19, day1_s20, day2_s19, day2_s20) =
        accepted.expect("no quiet activity-stage seed found in 256 attempts");
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let log = shard.daily_summary_exchange.take_current_state_log();
    let day1 = log.row(0).unwrap();
    assert_eq!(day1.epoch(), 25_550);
    assert_eq!(day1.exposed_infection_days(), day1_s19.as_slice());
    assert_eq!(day1.effective_exposed_infection_days(), day1_s20.as_slice());
    assert_eq!(
        day1_s19[e_coli], 2,
        "decay tail plus deferred record; the zero-level course is excluded"
    );
    assert_eq!(
        day1_s20[e_coli], 1,
        "only the decay tail has stored activity"
    );
    let day2 = log.row(1).unwrap();
    assert_eq!(day2.epoch(), 25_551);
    assert_eq!(day2.exposed_infection_days(), day2_s19.as_slice());
    assert_eq!(day2.effective_exposed_infection_days(), day2_s20.as_slice());
    assert_eq!(day2_s19[e_coli], 2);
    assert_eq!(
        day2_s20[e_coli], 2,
        "the previously deferred record now has its stored numerator"
    );
}

#[test]
fn applied_exposure_counters_are_a_stage_snapshot_not_a_reconstruction() {
    let epoch = 25_550u64;
    // Same deterministic quiet-seed structure: an attempt is accepted
    // only when the susceptible fixture record's stored activity stays
    // at its intended >= 0.5 band (no activity-stage emergence moved it).
    let mut accepted = None;
    for attempt in 0..256u64 {
        let seed = 0x5199_2026_0805u64.wrapping_add(attempt);
        let (mut shard, program) = route_test_shard_tracked_current_state(2);
        let e_coli = route_test_bacteria_idx("escherichia_coli");
        // Find (drug, mechanism) for e_coli whose stored activity
        // straddles the threshold at the 0.7 target: susceptible f16
        // >= 0.5, resistant comfortably below 0.5 even after f16
        // rounding. Maximize potency*penetration so the level stays in
        // the ordinary model range.
        let (drug_a, potency_a, pen_a, mechanism) = (0..program.drug_count())
            .filter_map(|drug| {
                let potency = program.pair_potency()[program.pair_index(e_coli, drug)];
                let pen = program.syndrome_drug_penetration()[drug];
                if potency <= 0.0 || pen <= 0.0 {
                    return None;
                }
                let mechanism = (0..program.mechanism_count()).find(|&mechanism| {
                    let enhancement = program.mechanism_enhancement_by_drug()
                        [mechanism * program.drug_count() + drug];
                    program.mechanism_applies(mechanism, e_coli, drug)
                        && 0.7 * (1.0 - enhancement) < 0.49
                });
                mechanism.map(|mechanism| (drug, potency, pen, mechanism))
            })
            .max_by(|(_, p1, pen1, _), (_, p2, pen2, _)| {
                (p1 * pen1)
                    .partial_cmp(&(p2 * pen2))
                    .expect("potency*penetration is finite")
            })
            .expect("fixture needs an e_coli drug/mechanism straddling the threshold");
        // Person 0: susceptible record, activity at 0.7 -> S20 counts.
        let susceptible_record = push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
        route_test_start_drug_level(&mut shard, 0, drug_a, 0.7 / (potency_a * pen_a));
        // Person 1: same exposure but carrying the resistance mechanism
        // whose stored activity drops below 0.5 -> S19 counts, S20 not.
        let resistant_record =
            push_route_test_infection(&mut shard, &program, 1, e_coli, 1u64 << mechanism, 0);
        route_test_start_drug_level(&mut shard, 1, drug_a, 0.7 / (potency_a * pen_a));
        shard.treatments.rebuild_activity_snapshot();
        shard.seed_infection_context_stocks();

        begin_freeze_apply(&mut shard, epoch, seed);
        // The independent oracle reads the post-stage, pre-mutation
        // model state — exactly what the counters captured.
        let (expected_s19, expected_s20) =
            expected_applied_exposure_counts(&shard, &program, epoch);
        if expected_s19[e_coli] == 2 && expected_s20[e_coli] == 1 {
            accepted = Some((
                shard,
                program,
                drug_a,
                susceptible_record,
                resistant_record,
                expected_s19[e_coli],
                expected_s20[e_coli],
            ));
            break;
        }
    }
    let (
        mut shard,
        program,
        drug_a,
        susceptible_record,
        resistant_record,
        captured_s19,
        captured_s20,
    ) = accepted.expect("no quiet activity-stage seed found in 256 attempts");
    let e_coli = route_test_bacteria_idx("escherichia_coli");

    // Post-stage mutations (a resistance transition, a level drop below
    // epsilon, and a drug stop) cannot change the captured row: the
    // counters are the applied-stage snapshot, never a publish-time
    // reconstruction.
    let context = InfectionProfileContext {
        hospital_acquired: false,
        hospitalized: false,
    };
    let new_profile = shard.infection_genotypes.transition_mask_with_context(
        &program,
        e_coli,
        shard.infections[e_coli].profile[susceptible_record],
        0x1F,
        false,
        context,
    );
    shard.infections[e_coli].profile[susceptible_record] = new_profile;
    shard.infections[e_coli].level[resistant_record] = 0.0;
    route_test_stop_drug(&mut shard, 0, drug_a);
    shard.treatments.rebuild_activity_snapshot();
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
    let log = shard.daily_summary_exchange.take_current_state_log();
    let row = log.row(0).unwrap();
    assert_eq!(
        row.exposed_infection_days()[e_coli],
        captured_s19,
        "post-stage mutations must not rewrite the captured S19 row"
    );
    assert_eq!(
        row.effective_exposed_infection_days()[e_coli],
        captured_s20,
        "post-stage mutations must not rewrite the captured S20 row"
    );
}

#[test]
fn current_state_rows_are_partition_stride_and_exchange_mode_invariant() {
    // Require identical committed S58/S60/S69/B13 rows and S67
    // hospitalized-sum numerators across lookahead modes, exchange modes
    // and collection strides. Compare S67 as exact integers. The
    // q/65535.0 conversion need not be binary-exact.
    let build_config = |worker_count| GenotypeEpochRuntimeConfig {
        people: 4_096,
        worker_count,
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
    let run_config = |passes, stride| GenotypeEpochRunConfig {
        passes,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: stride,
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
    let mut baseline: Option<(u64, u64, Vec<u64>)> = None;
    for (name, mode) in modes {
        let mut runtime =
            GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(4), mode);
        let report = runtime.run(run_config(10, 1));
        assert_eq!(report.completed_passes, 10, "{name}");
        assert_eq!(report.current_state_summaries.len(), 10, "{name}");
        let final_live_infection_bytes = report
            .workers
            .iter()
            .map(|worker| worker.infection_records * std::mem::size_of::<u64>())
            .sum::<usize>();
        assert!(
            report.clinical_activity_snapshot_capacity_bytes >= final_live_infection_bytes,
            "{name} must report at least one u64 snapshot slot per final live infection"
        );
        let daily_fingerprint = report.daily_summaries.fingerprint();
        let fingerprint = report.current_state_summaries.fingerprint();
        let s67_plane: Vec<u64> = report
            .resistance_summaries
            .row(9)
            .unwrap()
            .hospitalized_sum_q_by_pair()
            .to_vec();
        match baseline.replace((daily_fingerprint, fingerprint, s67_plane.clone())) {
            None => {}
            Some((expected_daily, expected_fingerprint, expected_s67)) => {
                assert_eq!(
                    expected_daily, daily_fingerprint,
                    "the {name} pipeline must publish identical daily rows"
                );
                assert_eq!(
                    expected_fingerprint, fingerprint,
                    "the {name} pipeline must publish identical current-state rows"
                );
                assert_eq!(
                    expected_s67, s67_plane,
                    "the {name} pipeline must publish the identical S67 plane"
                );
            }
        }
        // The run must materially exercise every family, otherwise the
        // comparison above proves nothing.
        let final_row = report.current_state_summaries.row(9).unwrap();
        let mut acquisition_events = 0u64;
        for row_idx in 0..report.daily_summaries.len() {
            let row = report.daily_summaries.row(row_idx).unwrap();
            let events = row.scalar(DailyScalar::InfectionAcquisitionEvents);
            acquisition_events += events;
            assert_eq!(
                row.infection_acquisition_events_in_preexisting_carriers_by_bacteria()
                    .iter()
                    .sum::<u64>()
                    + row
                        .infection_acquisition_events_in_preexisting_non_carriers_by_bacteria()
                        .iter()
                        .sum::<u64>(),
                events,
                "{name}: S26+S27 partitions every accepted event"
            );
            assert_eq!(
                row.infection_acquisition_events_carrier_at_acquisition_by_bacteria()
                    .iter()
                    .sum::<u64>()
                    + row
                        .infection_acquisition_events_non_carrier_at_acquisition_by_bacteria()
                        .iter()
                        .sum::<u64>(),
                events,
                "{name}: S53+S54 partitions every accepted event"
            );
            assert_eq!(
                row.infection_acquisition_events_by_bacteria_home_region()
                    .iter()
                    .sum::<u64>(),
                events,
                "{name}: S52 routes every accepted event to one home region"
            );
            let any_r_preexisting = row
                .infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria()
                .iter()
                .sum::<u64>()
                + row
                    .infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria()
                    .iter()
                    .sum::<u64>();
            let any_r_setting = row
                .infection_acquisition_events_with_any_r_hospital_by_bacteria()
                .iter()
                .sum::<u64>()
                + row
                    .infection_acquisition_events_with_any_r_community_by_bacteria()
                    .iter()
                    .sum::<u64>();
            assert_eq!(
                any_r_preexisting, any_r_setting,
                "{name}: S28+S29 and S87+S88 classify the same any-R events"
            );
        }
        assert!(
            acquisition_events > 0,
            "{name}: acquisition-context mode-invariance proof must exercise accepted events"
        );
        assert!(
            final_row.on_drug_by_drug().iter().sum::<u64>() > 0,
            "{name}: S58 must be nonzero"
        );
        assert!(
            final_row.infected_on_drug_by_pair().iter().sum::<u64>() > 0,
            "{name}: S60 must be nonzero"
        );
        assert!(
            final_row
                .infected_on_any_drug_by_bacteria()
                .iter()
                .sum::<u64>()
                > 0,
            "{name}: S69 must be nonzero"
        );
        assert!(
            final_row.infected_and_on_drug_people() > 0,
            "{name}: B13 must be nonzero"
        );
        assert!(
            final_row.with_resistance_people() > 0,
            "{name}: B10 must be nonzero"
        );
        assert!(
            final_row.infected_people_by_syndrome().iter().sum::<u64>() > 0,
            "{name}: S81 must be nonzero"
        );
        assert!(
            final_row
                .infections_by_bacteria_syndrome()
                .iter()
                .sum::<u64>()
                > 0,
            "{name}: S83 must be nonzero"
        );
        assert!(
            final_row.on_drug_by_region_drug().iter().sum::<u64>() > 0,
            "{name}: S68 must be nonzero"
        );
        assert!(
            final_row.living_by_region_age().iter().sum::<u64>() > 0,
            "{name}: shared B25/S84/S89 stock must be nonzero"
        );
        assert!(
            final_row.hospitalized_by_region().iter().sum::<u64>() > 0,
            "{name}: S85 must be nonzero"
        );
        assert!(
            final_row.exposed_infection_days().iter().sum::<u64>() > 0,
            "{name}: S19 must be nonzero"
        );
        assert!(
            final_row
                .effective_exposed_infection_days()
                .iter()
                .sum::<u64>()
                > 0,
            "{name}: S20 must be nonzero"
        );
        assert!(
            s67_plane.iter().any(|&bits| bits != 0),
            "{name}: S67 hospitalized sums must be nonzero"
        );
        // Post-rule rows of the final day equal the independent
        // final-slab scan summed over workers (S58/S60/B13).
        let scan = sum_schema6_output_scans(&report.workers);
        assert_eq!(
            final_row.on_drug_by_drug(),
            scan.on_drug_by_drug.as_slice(),
            "{name}: final S58 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.infected_on_drug_by_pair(),
            scan.infected_on_drug_by_pair.as_slice(),
            "{name}: final S60 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.infected_and_on_drug_people(),
            scan.infected_and_on_drug_people,
            "{name}: final B13 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.with_resistance_people(),
            scan.with_resistance_people,
            "{name}: final B10 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.infected_people_by_syndrome(),
            scan.infected_people_by_syndrome.as_slice(),
            "{name}: final S81 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.infections_by_bacteria_syndrome(),
            scan.infections_by_bacteria_syndrome.as_slice(),
            "{name}: final S83 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.on_drug_by_region_drug(),
            scan.on_drug_by_region_drug.as_slice(),
            "{name}: final S68 row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.living_by_region_age(),
            scan.living_by_region_age.as_slice(),
            "{name}: final regional-age row must equal the final-slab scan"
        );
        assert_eq!(
            final_row.hospitalized_by_region(),
            scan.hospitalized_by_region.as_slice(),
            "{name}: final S85 row must equal the final-slab scan"
        );
        // Compare S67 with independent post-rule slab scans using D01
        // care tags, exactly in integer numerators.
        let mut expected_s67 = vec![0u64; s67_plane.len()];
        for worker in &report.workers {
            for (expected, &sum_q) in expected_s67.iter_mut().zip(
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
        assert_eq!(
            s67_plane.as_slice(),
            expected_s67.as_slice(),
            "{name}: the S67 numerator plane must be exactly the independent post-rule tagged scans"
        );
    }

    // Worker partitions: the engine itself does not publish identical
    // trajectories across worker counts (the daily rows already differ),
    // so the cross-partition proof is the scan oracle — under the
    // single-worker partition the committed post-rule rows must still
    // equal the independent tagged scan, including the S67 grid sums.
    let mut single =
        GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(1), modes[0].1);
    let single_report = single.run(run_config(10, 1));
    let single_scan = sum_schema6_output_scans(&single_report.workers);
    let single_final = single_report.current_state_summaries.row(9).unwrap();
    assert_eq!(
        single_final.on_drug_by_drug(),
        single_scan.on_drug_by_drug.as_slice(),
        "single-worker final S58 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.infected_on_drug_by_pair(),
        single_scan.infected_on_drug_by_pair.as_slice(),
        "single-worker final S60 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.infected_and_on_drug_people(),
        single_scan.infected_and_on_drug_people,
        "single-worker final B13 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.with_resistance_people(),
        single_scan.with_resistance_people,
        "single-worker final B10 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.infected_people_by_syndrome(),
        single_scan.infected_people_by_syndrome.as_slice(),
        "single-worker final S81 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.infections_by_bacteria_syndrome(),
        single_scan.infections_by_bacteria_syndrome.as_slice(),
        "single-worker final S83 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.on_drug_by_region_drug(),
        single_scan.on_drug_by_region_drug.as_slice(),
        "single-worker final S68 row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.living_by_region_age(),
        single_scan.living_by_region_age.as_slice(),
        "single-worker final regional-age row must equal the final-slab scan"
    );
    assert_eq!(
        single_final.hospitalized_by_region(),
        single_scan.hospitalized_by_region.as_slice(),
        "single-worker final S85 row must equal the final-slab scan"
    );
    let single_s67 = single_report
        .resistance_summaries
        .row(9)
        .unwrap()
        .hospitalized_sum_q_by_pair()
        .to_vec();
    let mut single_expected_s67 = vec![0u64; single_s67.len()];
    for worker in &single_report.workers {
        for (expected, &sum_q) in single_expected_s67.iter_mut().zip(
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
    assert_eq!(
        single_s67.as_slice(),
        single_expected_s67.as_slice(),
        "single-worker S67 numerator plane must be exactly the independent post-rule tagged scans"
    );

    // Collection-stride invariance: stride 2 must return every other
    // stride-1 row.
    let mut strided =
        GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(4), modes[0].1);
    let strided_report = strided.run(run_config(10, 2));
    assert_eq!(strided_report.current_state_summaries.len(), 5);
    let mut dense =
        GenotypeEpochRuntime::new_with_exchange_mode_for_test(build_config(4), modes[0].1);
    let dense_report = dense.run(run_config(10, 1));
    for (strided_idx, dense_idx) in (0..5).map(|idx| (idx, idx * 2)) {
        let strided_daily = strided_report.daily_summaries.row(strided_idx).unwrap();
        let dense_daily = dense_report.daily_summaries.row(dense_idx).unwrap();
        assert_eq!(strided_daily.epoch(), dense_daily.epoch());
        for &field in &DAILY_SCALAR_ORDER {
            assert_eq!(
                strided_daily.scalar(field),
                dense_daily.scalar(field),
                "daily scalar {field:?} must be collection-stride invariant"
            );
        }
        for &field in &DailyClinicalEpisodeCount::ALL {
            assert_eq!(
                strided_daily.clinical_episode(field),
                dense_daily.clinical_episode(field),
                "clinical episode field {field:?} must be collection-stride invariant"
            );
        }
        for &field in &DAILY_BACTERIA_COUNT_ORDER {
            assert_eq!(
                strided_daily.by_bacteria(field),
                dense_daily.by_bacteria(field),
                "daily bacteria field {field:?} must be collection-stride invariant"
            );
        }
        assert_eq!(
            strided_daily.infection_acquisition_people_by_syndrome(),
            dense_daily.infection_acquisition_people_by_syndrome()
        );
        assert_eq!(
            strided_daily.deaths_infected_by_bacteria_region(),
            dense_daily.deaths_infected_by_bacteria_region()
        );
        assert_eq!(
            strided_daily.deaths_by_region(),
            dense_daily.deaths_by_region()
        );
        assert_eq!(
            strided_daily.deaths_by_region_age(),
            dense_daily.deaths_by_region_age()
        );
        assert_eq!(
            strided_daily.syndrome_deaths_sepsis_by_region(),
            dense_daily.syndrome_deaths_sepsis_by_region()
        );
        assert_eq!(
            strided_daily.syndrome_deaths_infection_non_sepsis_by_region(),
            dense_daily.syndrome_deaths_infection_non_sepsis_by_region()
        );
        let strided_row = strided_report
            .current_state_summaries
            .row(strided_idx)
            .unwrap();
        let dense_row = dense_report.current_state_summaries.row(dense_idx).unwrap();
        assert_eq!(strided_row.epoch(), dense_row.epoch());
        assert_eq!(strided_row.on_drug_by_drug(), dense_row.on_drug_by_drug());
        assert_eq!(
            strided_row.infected_on_drug_by_pair(),
            dense_row.infected_on_drug_by_pair()
        );
        assert_eq!(
            strided_row.infected_on_any_drug_by_bacteria(),
            dense_row.infected_on_any_drug_by_bacteria()
        );
        assert_eq!(
            strided_row.infected_and_on_drug_people(),
            dense_row.infected_and_on_drug_people()
        );
        assert_eq!(
            strided_row.exposed_infection_days(),
            dense_row.exposed_infection_days()
        );
        assert_eq!(
            strided_row.effective_exposed_infection_days(),
            dense_row.effective_exposed_infection_days()
        );
        assert_eq!(
            strided_row.with_resistance_people(),
            dense_row.with_resistance_people()
        );
        assert_eq!(
            strided_row.infected_people_by_syndrome(),
            dense_row.infected_people_by_syndrome()
        );
        assert_eq!(
            strided_row.infections_by_bacteria_syndrome(),
            dense_row.infections_by_bacteria_syndrome()
        );
        assert_eq!(
            strided_row.on_drug_by_region_drug(),
            dense_row.on_drug_by_region_drug()
        );
        assert_eq!(
            strided_row.living_by_region_age(),
            dense_row.living_by_region_age()
        );
        assert_eq!(
            strided_row.hospitalized_by_region(),
            dense_row.hospitalized_by_region()
        );
    }
}

#[test]
fn current_state_same_day_rows_match_independent_tagged_two_run_oracle() {
    // Epochs start at 25_550. A 9-pass run ends after day 8. Compare its
    // independent final scan with row 8 of a 10-pass run to check that
    // every published stock, including S69, reflects day 8 after rules.
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 4_096,
        worker_count: 2,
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
    let run_config = |passes| GenotypeEpochRunConfig {
        passes,
        epoch_start: 25_550,
        seed: 0x5EED_2026_0803,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let mut long_runtime = GenotypeEpochRuntime::new(build_config());
    let long_report = long_runtime.run(run_config(10));
    let mut short_runtime = GenotypeEpochRuntime::new(build_config());
    let short_report = short_runtime.run(run_config(9));

    let scan = sum_schema6_output_scans(&short_report.workers);
    let post_rule_row = long_report.current_state_summaries.row(8).unwrap();
    assert_eq!(
        post_rule_row.on_drug_by_drug(),
        scan.on_drug_by_drug.as_slice()
    );
    assert_eq!(
        post_rule_row.infected_on_drug_by_pair(),
        scan.infected_on_drug_by_pair.as_slice()
    );
    assert_eq!(
        post_rule_row.infected_and_on_drug_people(),
        scan.infected_and_on_drug_people
    );
    assert_eq!(
        post_rule_row.with_resistance_people(),
        scan.with_resistance_people
    );
    assert_eq!(
        post_rule_row.on_drug_by_region_drug(),
        scan.on_drug_by_region_drug.as_slice()
    );
    assert_eq!(
        post_rule_row.living_by_region_age(),
        scan.living_by_region_age.as_slice()
    );
    assert_eq!(
        post_rule_row.hospitalized_by_region(),
        scan.hospitalized_by_region.as_slice()
    );
    let same_day_row = long_report.current_state_summaries.row(8).unwrap();
    assert_eq!(
        same_day_row.infected_on_any_drug_by_bacteria(),
        scan.infected_on_any_drug_by_bacteria.as_slice(),
        "S69 row 8 must equal the independent day-8 post-rule scan"
    );
}
