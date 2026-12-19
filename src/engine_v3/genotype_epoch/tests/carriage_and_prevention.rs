use super::*;

/// The resistance-wheel counterpart of `pair_clearance_due_for_test`.
fn pair_resistance_due_for_test(shard: &GenotypeShard, pair: u32, current_day: u64) -> Option<u32> {
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        let _ = current_day;
        shard
            .microbiome_resistance_wheel
            .projected_entries_for_test()
            .into_iter()
            .filter(|&(entry_pair, _)| entry_pair == pair)
            .map(|(_, due)| due)
            .min()
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        shard
            .microbiome_resistance_wheel
            .projected_entries_for_test(current_day)
            .into_iter()
            .filter(|&(entry_pair, _, _)| entry_pair == pair)
            .map(|(_, due, _)| due)
            .min()
    }
}

/// One host-eligible carriage mechanism for the bacterium whose exact
/// any-transition daily probability is provably positive in the resting
/// (no-drug, community) context, so a missing resistance schedule or an
/// unchanged profile can never be explained away by a zero-probability
/// mask. Deterministic: pure compiled-parameter arithmetic, no RNG.
fn carriage_mask_with_positive_transition(
    shard: &GenotypeShard,
    program: &V3ScientificProgram,
    bacteria: usize,
) -> u64 {
    let host_mask = program.host_eligible_mechanism_mask(bacteria);
    (0..program.mechanism_count())
        .map(|mechanism| 1u64 << mechanism)
        .find(|&mask| {
            host_mask & mask != 0
                && shard
                    .resistance_program
                    .microbiome_transition_any_probability_for_test(bacteria, mask, 0, false)
                    > 0.0
        })
        .expect("the freeze fixtures need a positive-probability carriage mechanism")
}

#[test]
fn positive_episode_freezes_due_carriage_work() {
    // Current-upstream carriage freeze: while ANY positive infection
    // episode owns the pair — here a below-threshold fading episode —
    // the pair's due carriage clearance is visited and consumed but not
    // executed, a resistance event due on the same day is likewise
    // consumed without mutating the stored profile, the deferred initial
    // resistance schedule is not installed, and the carriage record
    // survives the day untouched. A second, treatment-driven pass then
    // proves the dynamic (non-scheduled) resistance and
    // clearance-correction route is frozen on the same ownership.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    assert!(shard.acquisition_population.is_infected(bacteria, person));
    assert!(shard.infection_episode_present_predicate()(
        bacteria as u8,
        person as u32
    ));
    let carriage_mask = carriage_mask_with_positive_transition(&shard, &program, bacteria);
    // Commit real carriage on the owned pair through the production
    // commit path: the record's carrier flag is polled onto the owned
    // infection record exactly as a same-day carriage acquisition would
    // install it, and the clearance event is scheduled for the freeze
    // day itself.
    let freeze_day = 25_551u64;
    let profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, carriage_mask);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        carriage_mask,
        profile,
        (freeze_day - 10) as u32,
        freeze_day as u32,
        freeze_day - 1,
        0x9C0F_0001,
        true,
        false,
        None,
    );
    assert!(shard.microbiomes.contains(person, bacteria));
    assert!(shard
        .acquisition_population
        .has_microbiome(bacteria, person));
    assert_ne!(
        shard.infections[bacteria].clinical_flags[journey.record] & INFECTION_CARRIER,
        0,
        "the commit path marks the owned record as a carrier record"
    );
    // The production scheduler also installs a resistance event due
    // exactly on the freeze day, so the due-resistance branch is
    // exercised rather than only the clearance branch.
    let pair = microbiome_pair(person, bacteria, shard.program.bacteria_count());
    shard.schedule_microbiome_resistance(person, bacteria, freeze_day as u32, freeze_day - 1);
    assert_eq!(
        pair_resistance_due_for_test(&shard, pair, freeze_day),
        Some(freeze_day as u32),
        "the fixture installs a resistance event due on the freeze day"
    );
    // Drive the freeze day through the production progression.
    let (clearances, _, _, due_entries, absent_entries, superseded_entries) =
        shard.progress_microbiomes(freeze_day, 0x9C0F_0002, 0);
    assert_eq!(due_entries, 1, "the due clearance event is visited");
    assert_eq!(absent_entries, 0, "the carriage record exists");
    assert_eq!(superseded_entries, 0, "the event is current, not stale");
    assert_eq!(
        clearances, 0,
        "a frozen pair cannot clear carriage on the episode's day"
    );
    assert!(
        shard.microbiomes.contains(person, bacteria),
        "the carriage record survives the frozen day"
    );
    assert_eq!(
        shard.microbiomes.mask(person, bacteria),
        carriage_mask,
        "the due resistance event was consumed without mutating the stored profile"
    );
    assert_eq!(
        pair_resistance_due_for_test(&shard, pair, freeze_day),
        None,
        "the frozen resistance event is consumed, never held for later execution"
    );
    assert_eq!(
        pair_clearance_due_for_test(&shard, pair, freeze_day),
        None,
        "the freeze defers the initial carriage schedules entirely"
    );
    // Dynamic route: an active treatment puts the pair in the dynamic
    // (non-scheduled) progression scan; the freeze guard must skip both
    // the treatment-driven clearance correction and the dynamic
    // resistance progression on the same ownership.
    let drug = 57usize;
    assert!(
        program.pair_potency()[program.pair_index(bacteria, drug)] > 0.1,
        "the dynamic leg needs an active drug with carriage activity"
    );
    let _ = shard.treatments.start(person, drug, freeze_day as u32, 1.0);
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_microbiomes(freeze_day + 1, 0x9C0F_0003, 0);
    assert!(
        shard.microbiomes.contains(person, bacteria),
        "the dynamic route cannot clear a frozen pair"
    );
    assert_eq!(
        shard.microbiomes.mask(person, bacteria),
        carriage_mask,
        "the dynamic route cannot progress resistance on a frozen pair"
    );
    // The infection episode itself still owns the pair afterwards.
    assert!(shard.acquisition_population.is_infected(bacteria, person));
    assert!(shard
        .person_infections
        .find_bacteria(person, bacteria)
        .is_some());
}

#[test]
fn episode_retirement_resumes_carriage_scheduling_from_next_day() {
    // The release boundary: after a TRUE plain retirement (exact zero,
    // no steady-state replacement), the carrier pair is unblocked, the
    // compact eligibility bit reports carriage only, and fresh carriage
    // schedules are installed for the first eligible day (retirement
    // day + 1) — a due event skipped during the freeze is never held
    // and executed on the retirement day itself. Every schedule claim
    // is decoded from the real wheels, so the
    // `MICROBIOME_EVENT_UNSCHEDULED` sentinel cannot satisfy it
    // vacuously, and the released schedule is then executed through the
    // production wheel.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let carriage_mask = carriage_mask_with_positive_transition(&shard, &program, bacteria);
    let freeze_day = 25_551u64;
    let profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, carriage_mask);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        carriage_mask,
        profile,
        (freeze_day - 10) as u32,
        freeze_day as u32,
        freeze_day - 1,
        0x9C0F_0011,
        true,
        false,
        None,
    );
    let pair = microbiome_pair(person, bacteria, shard.program.bacteria_count());
    // Frozen day: the due clearance event is consumed without firing
    // and no carriage schedule is installed.
    let (clearances, _, _, due_entries, _, _) =
        shard.progress_microbiomes(freeze_day, 0x9C0F_0012, 0);
    assert_eq!((clearances, due_entries), (0, 1));
    assert!(shard.microbiomes.contains(person, bacteria));
    assert_eq!(pair_clearance_due_for_test(&shard, pair, freeze_day), None);
    assert_eq!(pair_resistance_due_for_test(&shard, pair, freeze_day), None);
    // Retire the episode at day T+1 through the exact-zero production
    // route; steady-state replacement is disabled so the pair becomes
    // genuinely absent (a replacement would keep ownership and must NOT
    // resume carriage — see the replacement/death test below). EQ-01 P3
    // G1: the retirement is an untreated decline (zero drug effect), so it
    // is not drug-assisted and takes no carriage-clearance draw; a
    // drug-assisted retirement of this carrier is covered by the G1 tests.
    shard.steady_state_clearance_replacement = false;
    let infection = &mut shard.infections[bacteria];
    infection.baseline_change[journey.record] = -1.0;
    infection.antibiotic_effect[journey.record] = 0.0;
    infection.response_multiplier[journey.record] = 1.0;
    let retire_day = freeze_day + 1;
    let retirement = shard.progress_infections(retire_day, 0xD1A6_0007);
    assert_eq!(
        (
            retirement.drug_assisted_clearances,
            retirement.drug_assisted_carriage_clearance_draws
        ),
        (0, 0),
        "an untreated retirement is not drug-assisted"
    );
    assert_eq!(
        shard.infections[bacteria].len(),
        0,
        "the exact-zero step retires the episode"
    );
    assert!(
        !shard.acquisition_population.is_infected(bacteria, person),
        "the compact infection bit is released by the real retirement"
    );
    assert!(
        shard.microbiomes.contains(person, bacteria),
        "the carriage record survives the episode retirement"
    );
    assert!(shard
        .acquisition_population
        .has_microbiome(bacteria, person));
    // The frozen event is not held: the retirement day's own microbiome
    // pass finds nothing due for the pair and clears nothing.
    let (same_day_clearances, _, _, same_day_due, _, _) =
        shard.progress_microbiomes(retire_day, 0x9C0F_0014, 0);
    assert_eq!(
        (same_day_clearances, same_day_due),
        (0, 0),
        "a skipped frozen event is never executed on the retirement day"
    );
    assert!(shard.microbiomes.contains(person, bacteria));
    // Non-vacuous resumption: real wheel entries exist for BOTH
    // schedules, each due no earlier than the first eligible day.
    let first_eligible = (retire_day + 1) as u32;
    let clearance_due = pair_clearance_due_for_test(&shard, pair, retire_day)
        .expect("retirement installs a real clearance schedule for the released carrier");
    assert!(
        clearance_due >= first_eligible,
        "the released clearance schedule starts no earlier than T+1 (got {clearance_due})"
    );
    let resistance_due = pair_resistance_due_for_test(&shard, pair, retire_day)
        .expect("retirement installs a real resistance schedule for the released carrier");
    assert!(
        resistance_due >= first_eligible,
        "the released resistance schedule starts no earlier than T+1 (got {resistance_due})"
    );
    // The released schedule executes: drive the production wheel to the
    // decoded due day and observe the carriage clear exactly once.
    let (released_clearances, _, _, released_due, _, _) =
        shard.progress_microbiomes(u64::from(clearance_due), 0x9C0F_0013, 0);
    assert_eq!(released_due, 1, "the released clearance event is visited");
    assert_eq!(
        released_clearances, 1,
        "the released schedule fires exactly once on its due day"
    );
    assert!(!shard.microbiomes.contains(person, bacteria));
}

#[test]
fn replacement_and_death_do_not_resume_carriage_scheduling() {
    // The two ownership-preserving retirement routes must NOT install
    // fresh carriage schedules. A steady-state replacement keeps a
    // record (and therefore episode ownership) on the pair, so the
    // release rescheduler must not run; death retires the records and
    // removes the person's carriage outright, again without resuming.
    // Both legs observe the real wheels: a release would install a
    // fresh entry, so an empty wheel after the boundary is the proof.
    let people = 1usize;

    // ---- Leg A: steady-state replacement retains ownership ----
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let carriage_mask = carriage_mask_with_positive_transition(&shard, &program, bacteria);
    let freeze_day = 25_551u64;
    let profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, carriage_mask);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        carriage_mask,
        profile,
        (freeze_day - 10) as u32,
        freeze_day as u32,
        freeze_day - 1,
        0x9C0F_0021,
        true,
        false,
        None,
    );
    let pair = microbiome_pair(person, bacteria, shard.program.bacteria_count());
    let (clearances, _, _, due_entries, _, _) =
        shard.progress_microbiomes(freeze_day, 0x9C0F_0022, 0);
    assert_eq!((clearances, due_entries), (0, 1));
    assert_eq!(pair_clearance_due_for_test(&shard, pair, freeze_day), None);
    // Retire at exact zero WITH the route-test replacement enabled: the
    // replacement record keeps ownership of the pair.
    assert!(shard.steady_state_clearance_replacement);
    let infection = &mut shard.infections[bacteria];
    infection.baseline_change[journey.record] = 0.0;
    infection.antibiotic_effect[journey.record] = 1.0;
    infection.response_multiplier[journey.record] = 1.0;
    let retire_day = freeze_day + 1;
    shard.progress_infections(retire_day, 0xD1A6_000E);
    assert_eq!(
        shard.infections[bacteria].len(),
        1,
        "the steady-state replacement installs a successor record"
    );
    assert!(
        shard.acquisition_population.is_infected(bacteria, person),
        "the replacement keeps episode ownership of the pair"
    );
    assert!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .is_some(),
        "the replacement keeps a canonical owner"
    );
    assert!(
        shard.microbiomes.contains(person, bacteria),
        "the carriage record survives the replacement"
    );
    assert_eq!(
        pair_clearance_due_for_test(&shard, pair, retire_day),
        None,
        "a steady-state replacement installs no fresh clearance schedule"
    );
    assert_eq!(
        pair_resistance_due_for_test(&shard, pair, retire_day),
        None,
        "a steady-state replacement installs no fresh resistance schedule"
    );
    // Corroborating pass: nothing was installed that any later day
    // could fire. The decisive evidence is the empty wheel above — any
    // call to the release rescheduler would have installed at least the
    // unconditional resistance entry for this positive-probability
    // mask.
    let (later_clearances, _, _, later_due, _, _) =
        shard.progress_microbiomes(retire_day + 5, 0x9C0F_0023, 0);
    assert_eq!(
        (later_clearances, later_due),
        (0, 0),
        "no released schedule fires after a steady-state replacement"
    );
    assert_eq!(
        pair_clearance_due_for_test(&shard, pair, retire_day + 5),
        None,
        "the wheels stay empty after a steady-state replacement"
    );
    assert!(shard.microbiomes.contains(person, bacteria));

    // ---- Leg B: death retires records and carriage without resuming ----
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let carriage_mask = carriage_mask_with_positive_transition(&shard, &program, bacteria);
    let freeze_day = 25_551u64;
    let profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, carriage_mask);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        carriage_mask,
        profile,
        (freeze_day - 10) as u32,
        freeze_day as u32,
        freeze_day - 1,
        0x9C0F_0031,
        true,
        false,
        None,
    );
    let pair = microbiome_pair(person, bacteria, shard.program.bacteria_count());
    let (clearances, _, _, due_entries, _, _) =
        shard.progress_microbiomes(freeze_day, 0x9C0F_0032, 0);
    assert_eq!((clearances, due_entries), (0, 1));
    shard.daily_summary.begin_day(true);
    shard.kill_person(person, freeze_day + 1, DEATH_CAUSE_BACKGROUND);
    shard.daily_summary.finish_distinct_people();
    assert_eq!(
        shard.infections[bacteria].len(),
        0,
        "death retires the owned record"
    );
    assert!(
        !shard.microbiomes.contains(person, bacteria),
        "death removes the carriage record"
    );
    assert!(!shard.acquisition_population.is_infected(bacteria, person));
    assert_eq!(
        pair_clearance_due_for_test(&shard, pair, freeze_day + 1),
        None,
        "death installs no fresh clearance schedule"
    );
    assert_eq!(
        pair_resistance_due_for_test(&shard, pair, freeze_day + 1),
        None,
        "death installs no fresh resistance schedule"
    );
    // Corroborating pass (the empty wheel above is the decisive proof —
    // any release rescheduler call would have installed an entry).
    let (after_death_clearances, _, _, after_death_due, _, _) =
        shard.progress_microbiomes(freeze_day + 6, 0x9C0F_0033, 0);
    assert_eq!(
        (after_death_clearances, after_death_due),
        (0, 0),
        "no released schedule fires after death"
    );
    assert_eq!(
        pair_clearance_due_for_test(&shard, pair, freeze_day + 6),
        None,
        "the wheels stay empty after death"
    );
}

#[test]
fn lingering_contract_rebound_reblocks_on_upcrossing() {
    // Follow one person through a downward crossing with all clinical
    // fields populated. Each crossing must update stocks and counters
    // once. A fixed visit tests whether the same generation stays
    // blocked, and replaying a stale application must change nothing.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let schedule_after_fresh = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    assert_eq!(
        schedule_after_fresh.map(|(day, _)| day),
        Some(25_550),
        "the fresh acquisition schedules from its day"
    );
    // ---- band invariants after the fixture's production down-cross ----
    assert_eq!(
        shard.active_infections_by_person[journey.person], 1,
        "physical occupancy is retained in the band"
    );
    assert_eq!(
        shard.active_clinical_infections_by_person[journey.person], 0,
        "the band record is not output-clinically active"
    );
    assert_eq!(shard.clinically_infected_people, 0);
    {
        let log = commit_route_test_day(&mut shard, 1);
        let row = log.row(log.len() - 1).expect("one committed row");
        assert_eq!(
            row.count(DailyInfectionContextField::CarrierInfections, bacteria)
                + row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
            0,
            "the band record holds no above-EPS context stock"
        );
        assert_published_context_matches_oracle(&shard, row);
    }
    // ---- up-cross, then engage every clinical plane (arranged state
    // mirroring the exact production increments). Park exactly at
    // INFECTION_EPS first so the up-cross step is an exact one-ulp move.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    assert_eq!(
        shard.active_clinical_infections_by_person[journey.person],
        1
    );
    assert_eq!(shard.clinically_infected_people, 1);
    let person = journey.person;
    let slot = shard.diagnostics.allocate();
    shard.diagnostics.initiate(slot, 25_552);
    shard.infections[bacteria].diagnostic_slot[journey.record] = slot;
    shard.identified_infections_by_person[person] += 1;
    #[cfg(any(test, debug_assertions))]
    {
        shard.identified_records_by_bacteria[bacteria] += 1;
        shard.resistance_tested_records_by_bacteria[bacteria] += 1;
    }
    shard.daily_summary_exchange.increment_testing_stock(
        shard.worker_id,
        DailyTestingField::IdentifiedInfections,
        bacteria,
    );
    shard.daily_summary_exchange.increment_testing_stock(
        shard.worker_id,
        DailyTestingField::ResistanceTestedInfections,
        bacteria,
    );
    let profile_id = shard.infections[bacteria].profile[journey.record];
    shard
        .infection_genotypes
        .retain_profile(bacteria, profile_id);
    shard.diagnostics.set_result(slot, profile_id, 0);
    let engaged_flags = INFECTION_CLINICAL_SYMPTOMATIC
        | INFECTION_CLINICAL_SEPSIS
        | INFECTION_CLINICAL_SEVERE_SYMPTOMATIC
        | INFECTION_SERIOUS_RESISTANCE
        | INFECTION_RESISTANCE_RESULT_READY;
    shard.infections[bacteria].clinical_flags[journey.record] |= engaged_flags;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[person],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
    shard.severe_symptomatic_infections_by_person[person] += 1;
    shard.serious_resistance_infections_by_person[person] += 1;
    assert_eq!(shard.diagnostics.active_records(), 1);
    // ---- production down-cross with every plane engaged: the strip
    // removes each plane exactly once, the record is retained ----
    step_to_exact_level(&mut shard, &journey, eps_predecessor, 25_553);
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.diagnostic_slot[journey.record], NO_DIAGNOSTIC_SLOT,
        "the strip releases the diagnostic slot"
    );
    assert_eq!(
        shard.diagnostics.active_records(),
        0,
        "the slot is released exactly once"
    );
    assert_eq!(shard.identified_infections_by_person[person], 0);
    #[cfg(any(test, debug_assertions))]
    {
        assert_eq!(shard.identified_records_by_bacteria[bacteria], 0);
        assert_eq!(shard.resistance_tested_records_by_bacteria[bacteria], 0);
    }
    assert_eq!(
        infection.clinical_flags[journey.record] & engaged_flags,
        INFECTION_CLINICAL_SEPSIS,
        "only sepsis is carried until the next onset stage"
    );
    assert_eq!(shard.symptomatic_infections_by_person[person], 0);
    assert_eq!(shard.symptomatic_people, 0);
    assert_eq!(shard.symptomatic_records_by_bacteria[bacteria], 0);
    assert_eq!(shard.sepsis_infections_by_person[person], 1);
    assert_eq!(shard.sepsis_people, 1);
    assert_eq!(shard.sepsis_records_by_bacteria[bacteria], 1);
    assert_eq!(shard.severe_symptomatic_infections_by_person[person], 0);
    assert_eq!(shard.serious_resistance_infections_by_person[person], 0);
    assert_eq!(
        shard.active_infections_by_person[person], 1,
        "physical occupancy survives the strip"
    );
    assert_eq!(shard.active_clinical_infections_by_person[person], 0);
    assert_eq!(shard.clinically_infected_people, 0);
    assert!(
        shard.acquisition_population.is_infected(bacteria, person),
        "the presence bit survives the strip"
    );
    assert_eq!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .map(|reference| reference.record as usize),
        Some(journey.record),
        "one canonical owner survives the strip"
    );
    {
        let log = commit_route_test_day(&mut shard, 2);
        let row = log.row(log.len() - 1).expect("one committed row");
        assert_eq!(
            row.count(DailyInfectionContextField::CarrierInfections, bacteria)
                + row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
            0,
            "the down-crossed record contributes no above-EPS stock"
        );
        assert_published_context_matches_oracle(&shard, row);
    }
    // The next day's early stage drains the carried flag before any
    // rebound in the later level update. No lingering onset draw occurs.
    let (evaluations, onsets, _) = shard.progress_sepsis_onset(25_554, 0x5E95_0015);
    assert_eq!((evaluations, onsets), (0, 0));
    assert!(shard.pending_lingering_sepsis_clears.is_empty());
    assert_eq!(shard.sepsis_people, 0);
    // ---- rebound through ordinary progression: active membership is
    // restored exactly once, nothing is resurrected ----
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_554);
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.level[journey.record].to_bits(),
        eps_successor.to_bits()
    );
    assert_eq!(shard.active_clinical_infections_by_person[person], 1);
    assert_eq!(shard.clinically_infected_people, 1);
    assert_eq!(
        infection.clinical_flags[journey.record] & engaged_flags,
        0,
        "rebound does not resurrect stripped clinical state"
    );
    assert_eq!(shard.symptomatic_people, 0);
    assert_eq!(shard.sepsis_people, 0);
    assert_eq!(
        infection.diagnostic_slot[journey.record], NO_DIAGNOSTIC_SLOT,
        "rebound does not resurrect the diagnostic slot"
    );
    assert_eq!(
        infection.stream[journey.record],
        record_stream_of(journey.fresh_stream),
        "rebound does not re-date the record"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        schedule_after_fresh,
        "rebound creates no new follow-up schedule"
    );
    {
        let log = commit_route_test_day(&mut shard, 3);
        let row = log.row(log.len() - 1).expect("one committed row");
        assert_eq!(
            row.count(DailyInfectionContextField::CarrierInfections, bacteria)
                + row.count(DailyInfectionContextField::NonCarrierInfections, bacteria),
            1,
            "the rebound restores the above-EPS stock exactly once"
        );
        assert_published_context_matches_oracle(&shard, row);
    }
    // Limit the walk to this one-person group. The production predicate
    // visits the pair but records zero eligible pairs and zero events.
    // With blocking disabled, the same visit emits the target event.
    // The rebound seed 0xf9fd58a0e6bf1bec establishes a visit only.
    // For emission at the fixture ratio use internal generation seed
    // 0xa36e51460f323eff on day 25,552 and event stream
    // 0x00042e9d92adc0c6 (visit unit 0.9999999999999999, event unit
    // 0.000063813657724232087).
    let context_idx = shard.acquisition_population.context(person).index();
    shard.acquisition_envelopes = std::sync::Arc::new(
        shard
            .acquisition_envelopes
            .zeroed_except_infection(bacteria, context_idx),
    );
    let witness_seed = 0xa36e_5146_0f32_3effu64;
    let witness_day = 25_552u64;
    let production_predicate = shard.infection_episode_present_predicate();
    assert!(
        production_predicate(bacteria as u8, person as u32),
        "the rebound record must block under the production predicate"
    );
    let block_none = |_: u8, _: u32| false;
    let mut production_events = Vec::new();
    let production_report = shard.acquisition_population.generate_infection_events(
        &shard.acquisition_program,
        &shard.acquisition_envelopes,
        witness_day,
        witness_seed,
        &mut production_events,
        &production_predicate,
        None,
    );
    drop(production_predicate);
    assert_eq!(
        production_report.groups_visited, 1,
        "the target group is visited"
    );
    assert_eq!(
        production_report.envelope_candidates, 1,
        "the pair is walked"
    );
    assert_eq!(
        production_report.eligible_candidates, 0,
        "the rebound pair has zero eligibility under production"
    );
    assert_eq!(
        production_events
            .iter()
            .filter(|event| {
                event.bacteria as usize == bacteria && event.person as usize == person
            })
            .count(),
        0,
        "the rebound pair emits zero events under production"
    );
    let mut unblocked_events = Vec::new();
    let unblocked_report = shard.acquisition_population.generate_infection_events(
        &shard.acquisition_program,
        &shard.acquisition_envelopes,
        witness_day,
        witness_seed,
        &mut unblocked_events,
        &block_none,
        None,
    );
    assert_eq!(
        production_report.envelope_candidates, unblocked_report.envelope_candidates,
        "the envelope walk is predicate-independent"
    );
    assert_eq!(
        unblocked_report.eligible_candidates, 1,
        "the pair is eligible only with the predicate removed"
    );
    assert_eq!(
        unblocked_events.len(),
        1,
        "block-none emits exactly one event"
    );
    assert_eq!(
        unblocked_events[0].stream, 0x0004_2e9d_92ad_c0c6u64,
        "…and it is the exact pinned target event"
    );
    assert_eq!(unblocked_events[0].person as usize, person);
    assert_eq!(unblocked_events[0].bacteria as usize, bacteria);
    // ---- stale duplicate application: an idempotent no-op ----
    let stream_before = shard.infections[bacteria].stream[journey.record];
    let level_before = shard.infections[bacteria].level[journey.record];
    let (report, _stale_stream) = apply_second_event(&mut shard, &journey, 25_555);
    assert_eq!(
        report.infection.events, 1,
        "the stale event is evaluated, not lost"
    );
    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1, "the stale event is a no-op");
    assert_eq!(infection.stream[journey.record], stream_before);
    assert_eq!(infection.level[journey.record], level_before);
    assert_eq!(shard.active_infections_by_person[person], 1);
    assert_eq!(shard.active_clinical_infections_by_person[person], 1);
    assert_eq!(shard.clinically_infected_people, 1);
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        schedule_after_fresh,
        "the stale event does not re-date the schedule"
    );
}

#[test]
fn exclusive_profile_refclass_survives_crossings_transitions_and_reclaim() {
    // Track references by exact genotype ID through production threshold
    // crossings, noncanonical raise-only transitions, replacement,
    // retirement, death and explicit reclamation. Active and retained
    // references are mutually exclusive for each slab record.
    // active_count[id] == slab records above EPS on id; retained_refs[id]
    // == slab records at/below EPS on id + live diagnostic snapshots.
    let program_bacteria;
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.collect_testing_summary = false;
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); 1],
        vec![0.0; 1],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    program_bacteria = program.bacteria_count();

    // ---- Leg 1: the decisive noncanonical raise-only case (immutable
    // genotype.rs regression substrate): an arbitrary profile whose
    // raise-only transition to 0x0040_0002 keeps the OLD id. Demote,
    // reclaim, promote: the exact id and the bitwise vector survive;
    // active summaries disappear and reappear exactly once. A canonical
    // -mask promotion would fail every ID assertion below.
    let case_mask = 0x0000_0000_0040_0002u64;
    let bacteria = (0..program_bacteria)
        .find(|&bacteria| program.host_eligible_mechanism_mask(bacteria) & case_mask == case_mask)
        .expect("a host-eligible bacterium for the case mask must exist");
    let canonical_id = shard
        .infection_genotypes
        .activate_mask(&program, bacteria, case_mask);
    // The canonical activation has no slab record; balance it out before
    // the real construction so counts track slab ownership exactly.
    shard.infection_genotypes.deactivate(bacteria, canonical_id);
    let canonical_profile = shard
        .infection_genotypes
        .profile(bacteria, canonical_id)
        .to_vec();
    let mut old_profile = canonical_profile.clone();
    let override_lane = old_profile
        .iter()
        .position(|&value| value < program.max_resistance_level())
        .expect("the case profile must contain a non-maximum lane");
    old_profile[override_lane] = program.max_resistance_level();
    let old_id = shard
        .infection_genotypes
        .activate_profile(bacteria, &old_profile);
    assert_ne!(
        old_id, canonical_id,
        "the noncanonical profile is its own id"
    );
    let record = shard.infections[bacteria].push(
        0u32, 0x5EED, case_mask, case_mask, old_id, 0, 1.0, 0.0, 1.0, 0, -30.0, 0, false, true,
        false,
    );
    shard
        .infection_mechanism_tracker
        .activate(bacteria, case_mask);
    let link = shard.person_infections.insert(0, bacteria, record);
    shard.infections[bacteria].person_link[record] = link;
    shard.active_infections_by_person[0] += 1;
    shard.active_above_eps_infections_by_person[0] += 1;
    increment_person_count(
        &mut shard.active_clinical_infections_by_person[0],
        &mut shard.clinically_infected_people,
    );
    // Mirror the production tracker update for this manual above-epsilon
    // insertion. This fixture disables exchange writes.
    current_state::infection_activated(
        &shard.daily_summary_exchange,
        &mut shard.current_state,
        shard.worker_id,
        0,
        bacteria,
        0,
        program.included_in_clinical_population_summary(bacteria),
        shard
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria, old_id),
        shard.treatments.current_mask(0),
        program.drug_count(),
    );
    shard.seed_infection_context_stocks();
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (1, 0),
        "one active record reference at construction"
    );
    let mechanism_one = case_mask.trailing_zeros() as usize;
    let mechanism_two = 63 - case_mask.leading_zeros() as usize;
    for mechanism in [mechanism_one, mechanism_two] {
        assert_eq!(
            shard.infection_mechanism_tracker.counts()
                [bacteria * program.mechanism_count() + mechanism],
            1
        );
    }
    // Demote through a real production down-cross.
    shard.infections[bacteria].baseline_change[record] = LINGERING_LEVEL - 1.0;
    shard.immune_clearance = false;
    shard.progress_infections(25_551, 0xD1A6_000D);
    let band_level = shard.infections[bacteria].level[record];
    assert!((0.0001..=INFECTION_EPS).contains(&band_level));
    assert_eq!(
        shard.infections[bacteria].profile[record], old_id,
        "demotion preserves the exact slab profile id"
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (0, 1),
        "demoted: zero active, one retained, exact id"
    );
    for mechanism in [mechanism_one, mechanism_two] {
        assert_eq!(
            shard.infection_mechanism_tracker.counts()
                [bacteria * program.mechanism_count() + mechanism],
            0,
            "the active-only tracker drops the demoted record"
        );
    }
    let (mic_sum, _, mechanism_counts, _, _, _) = shard.debug_genotype_detail_stocks();
    for mechanism in [mechanism_one, mechanism_two] {
        assert_eq!(
            mechanism_counts[bacteria * program.mechanism_count() + mechanism],
            0,
            "active mechanism summaries vanish at the down-cross"
        );
    }
    assert!(
        mic_sum.iter().all(|&value| value == 0.0),
        "active MIC summaries vanish at the down-cross"
    );
    // The explicit reclaim pass keeps the retained profile alive.
    shard.infection_genotypes.reclaim_inactive_profiles();
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (0, 1),
        "the retained profile survives the reclaim pass"
    );
    // Promote through a real production up-cross.
    shard.infections[bacteria].baseline_change[record] = 0.01;
    shard.progress_infections(25_552, 0xD1A6_000E);
    assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
    assert_eq!(
        shard.infections[bacteria].profile[record], old_id,
        "promotion preserves the exact slab profile id"
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (1, 0),
        "promoted: active again, retained released, exact id"
    );
    assert_eq!(
        shard.infection_genotypes.profile(bacteria, old_id),
        old_profile.as_slice(),
        "the exact stored resistance vector survives the round trip"
    );
    for mechanism in [mechanism_one, mechanism_two] {
        assert_eq!(
            shard.infection_mechanism_tracker.counts()
                [bacteria * program.mechanism_count() + mechanism],
            1,
            "the tracker restores the promoted record exactly once"
        );
    }

    // ---- Leg 2: two records share one id (one active, one lingering)
    // plus one diagnostic snapshot: exact (1 active, 2 retained).
    let (mut shard, program) = route_test_shard(2);
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.collect_testing_summary = false;
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); 2],
        vec![0.0; 2],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    shard.infections[bacteria].baseline_change[journey.record] = 0.0;
    shard.infections[bacteria].antibiotic_effect[journey.record] = 0.0;
    shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
    let shared_mask = shard.infections[bacteria].any_mask[journey.record];
    let shared_id = shard.infections[bacteria].profile[journey.record];
    let active_record =
        push_route_test_infection(&mut shard, &program, 1, bacteria, shared_mask, 0);
    assert_eq!(
        shard.infections[bacteria].profile[active_record], shared_id,
        "the same canonical mask maps to the same profile id"
    );
    shard.seed_infection_context_stocks();
    let slot = shard.diagnostics.allocate();
    shard.diagnostics.initiate(slot, 25_551);
    shard.infections[bacteria].diagnostic_slot[journey.record] = slot;
    shard.identified_infections_by_person[journey.person] += 1;
    shard
        .infection_genotypes
        .retain_profile(bacteria, shared_id);
    shard.diagnostics.set_result(slot, shared_id, 0);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, shared_id),
        (1, 2),
        "one active (person 1), two retained (lingering record + snapshot)"
    );

    // ---- Leg 3: bounce crossings at exact EPS (demote AT the
    // threshold, no bounce, no leak/underflow). Person 1's record
    // rides the boundaries through production.
    let record = active_record;
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let infection = &mut shard.infections[bacteria];
    infection.level[record] = eps_successor;
    infection.baseline_change[record] = INFECTION_EPS - eps_successor;
    infection.antibiotic_effect[record] = 0.0;
    infection.response_multiplier[record] = 1.0;
    shard.progress_infections(25_552, 0xD1A6_000F);
    assert_eq!(
        shard.infections[bacteria].level[record].to_bits(),
        INFECTION_EPS.to_bits(),
        "the exact threshold is a demotion"
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, shared_id),
        (0, 3),
        "demoted at exact EPS: zero active (both records now lingering)"
    );
    // One ULP below EPS remains physically present: no crossing and no
    // retained-reference change.
    shard.infections[bacteria].baseline_change[record] = eps_predecessor - INFECTION_EPS;
    shard.progress_infections(25_553, 0xD1A6_0010);
    assert_eq!(
        shard.infections[bacteria].level[record].to_bits(),
        eps_predecessor.to_bits()
    );
    assert!(shard.infections[bacteria].level[record] > 0.0001);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, shared_id),
        (0, 3),
        "no bounce below the threshold"
    );
    // One ULP above: one promotion, retained released.
    shard.infections[bacteria].baseline_change[record] = eps_successor - eps_predecessor;
    shard.progress_infections(25_554, 0xD1A6_0011);
    assert_eq!(
        shard.infections[bacteria].level[record].to_bits(),
        eps_successor.to_bits()
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, shared_id),
        (1, 2),
        "exactly one promotion at the up-cross"
    );

    // ---- Leg 4: lingering noncanonical transition with a diagnostic
    // snapshot on the old id. The slab ref transfers to the exact
    // derived profile; the snapshot keeps the old id alive until
    // release; every active plane stays zero throughout.
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.collect_testing_summary = false;
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); 1],
        vec![0.0; 1],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = (0..program.bacteria_count())
        .find(|&bacteria| {
            let host_mask = program.host_eligible_mechanism_mask(bacteria);
            host_mask & case_mask == case_mask && host_mask & !case_mask != 0
        })
        .expect("the transition fixture needs the case mask plus one extra host bit");
    let canonical_id = shard
        .infection_genotypes
        .activate_mask(&program, bacteria, case_mask);
    shard.infection_genotypes.deactivate(bacteria, canonical_id);
    let canonical_profile = shard
        .infection_genotypes
        .profile(bacteria, canonical_id)
        .to_vec();
    let mut old_profile = canonical_profile.clone();
    old_profile[override_lane] = program.max_resistance_level();
    let old_id = shard
        .infection_genotypes
        .activate_profile(bacteria, &old_profile);
    let record = shard.infections[bacteria].push(
        0u32, 0x5EED, case_mask, case_mask, old_id, 0, 1.0, 0.0, 1.0, 0, -30.0, 0, false, true,
        false,
    );
    shard
        .infection_mechanism_tracker
        .activate(bacteria, case_mask);
    let link = shard.person_infections.insert(0, bacteria, record);
    shard.infections[bacteria].person_link[record] = link;
    shard.active_infections_by_person[0] += 1;
    shard.active_above_eps_infections_by_person[0] += 1;
    increment_person_count(
        &mut shard.active_clinical_infections_by_person[0],
        &mut shard.clinically_infected_people,
    );
    // The fixture inserts an above-epsilon record directly. Update the
    // tracker as production does, even with exchange writes disabled.
    current_state::infection_activated(
        &shard.daily_summary_exchange,
        &mut shard.current_state,
        shard.worker_id,
        0,
        bacteria,
        0,
        program.included_in_clinical_population_summary(bacteria),
        shard
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria, old_id),
        shard.treatments.current_mask(0),
        program.drug_count(),
    );
    shard.seed_infection_context_stocks();
    // Demote the freshly pushed record through the production crossing.
    shard.infections[bacteria].baseline_change[record] = LINGERING_LEVEL - 1.0;
    shard.immune_clearance = false;
    shard.progress_infections(25_551, 0xD1A6_0012);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (0, 1)
    );
    // Diagnostic snapshot on the old id.
    let slot = shard.diagnostics.allocate();
    shard.diagnostics.initiate(slot, 25_552);
    shard.infections[bacteria].diagnostic_slot[record] = slot;
    shard.identified_infections_by_person[0] += 1;
    shard.infection_genotypes.retain_profile(bacteria, old_id);
    shard.diagnostics.set_result(slot, old_id, 0);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (0, 2),
        "lingering record plus diagnostic snapshot"
    );
    // (a) exact no-op transition (same mask, old already dominates):
    // identity preserved, no ref churn.
    let next_id = shard
        .infection_genotypes
        .transition_retained_mask(&program, bacteria, old_id, case_mask, true);
    assert_eq!(next_id, old_id, "identity on the exact no-op");
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_id),
        (0, 2)
    );
    // (b) a dominating mask derives a NEW profile: the slab ref
    // transfers; the snapshot keeps the old id; active planes stay zero.
    let host_mask = program.host_eligible_mechanism_mask(bacteria);
    let extra_bit = host_mask & !case_mask;
    assert_ne!(
        extra_bit, 0,
        "the transition fixture must exercise a distinct dominating mask"
    );
    {
        let new_mask = case_mask | (extra_bit & extra_bit.wrapping_neg());
        let new_id = shard
            .infection_genotypes
            .transition_retained_mask(&program, bacteria, old_id, new_mask, true);
        shard.infections[bacteria].profile[record] = new_id;
        shard.infections[bacteria].any_mask[record] = new_mask;
        assert_ne!(new_id, old_id, "the dominating mask derives a new profile");
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, old_id),
            (0, 1),
            "only the snapshot retains the old id"
        );
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, new_id),
            (0, 1),
            "the slab ref moved to the exact derived profile"
        );
        let new_canonical_id = shard
            .infection_genotypes
            .intern_canonical_mask(&program, bacteria, new_mask);
        let expected_derived: Vec<f64> = old_profile
            .iter()
            .zip(
                shard
                    .infection_genotypes
                    .profile(bacteria, new_canonical_id),
            )
            .map(|(&old, &new)| old.max(new))
            .collect();
        assert_eq!(
            shard.infection_genotypes.profile(bacteria, new_id),
            expected_derived.as_slice(),
            "the derived vector is the component-wise max"
        );
        assert_eq!(
            shard.infection_mechanism_tracker.counts()
                [bacteria * program.mechanism_count() + mechanism_one],
            0,
            "no active mechanism membership while lingering"
        );
        // Release the diagnostic snapshot; the old id reclaims only now.
        let released = shard.diagnostics.release(slot);
        assert_eq!(released, old_id);
        shard
            .infection_genotypes
            .release_profile(bacteria, released);
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, old_id),
            (0, 0),
            "the old id is fully released before the reclaim pass"
        );
        shard.infection_genotypes.reclaim_inactive_profiles();
        assert_eq!(
            shard
                .infection_genotypes
                .active_and_retained_counts(bacteria, new_id),
            (0, 1),
            "the derived profile survives the reclaim pass"
        );
    }

    // ---- Leg 5: active and lingering retirement, replacement, death,
    // then reclaim — no stale id, leak, or underflow.
    let (mut shard, program) = route_test_shard(2);
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.collect_testing_summary = false;
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); 2],
        vec![0.0; 2],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let active_record = push_route_test_infection(&mut shard, &program, 1, bacteria, 1u64 << 3, 0);
    let active_id = shard.infections[bacteria].profile[active_record];
    shard.seed_infection_context_stocks();
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let lingering_id = shard.infections[bacteria].profile[journey.record];
    assert_ne!(
        active_id, lingering_id,
        "retirement and death must release two distinct profile ids"
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, active_id),
        (1, 0)
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, lingering_id),
        (0, 1)
    );
    // Lingering retirement through production: the retained ref goes.
    shard.steady_state_clearance_replacement = false;
    shard.infections[bacteria].baseline_change[journey.record] = -1.0;
    shard.progress_infections(25_551, 0xD1A6_0013);
    assert!(shard
        .person_infections
        .find_bacteria(journey.person, bacteria)
        .is_none());
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, lingering_id),
        (0, 0),
        "lingering retirement releases the retained reference"
    );
    // Death retires the active record through the same transaction.
    shard.kill_person(1, 25_552, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, active_id),
        (0, 0),
        "death releases the active reference exactly once"
    );
    assert!(
        shard.infection_genotypes.reclaim_inactive_profiles() >= 2,
        "both fully released profiles reclaim"
    );
    assert_eq!(
        shard
            .infection_mechanism_tracker
            .counts()
            .iter()
            .sum::<u64>(),
        0
    );
}

// Current v1 observes carriage incorporation immediately after profile
// sampling, before either same-day clearance gate. Drive all three
// outcomes through the production scalar apply path, with both commit
// routes and retained/non-retained output modes. Retention may expose B16
// earlier, but it must never alter final state or the diagnostic checksum.
#[test]
fn local_persistence_b16_observes_sampling_before_both_clearance_gates() {
    #[derive(Clone, Copy, Debug)]
    enum ClearanceCase {
        Baseline,
        Treatment,
        Survivor,
    }

    let (shard, program) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
    let (bacteria, drug, m_susc, _) =
        crossed_prevention_quadruple(&program, &shard.acquisition_program);
    let seed = 0xA17E_5EEDu64;
    let run_case = |case: ClearanceCase, direct_commit: bool, retained: bool| {
        let (mut shard, program) =
            route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
        shard.acquisition_events = true;
        shard.acquisition_direct_microbiome_commit_override_for_test = Some(direct_commit);
        let person = (0..shard.people)
            .find(|&person| !shard.microbiomes.contains(person, bacteria))
            .expect("fixture requires a non-carrier person");
        let _ = shard.treatments.start(person, drug, 0, 1.0);
        shard.treatments.rebuild_activity_snapshot();
        let genotype = 1u64 << m_susc;
        let observations: Vec<ProfileObservation> = (0
            ..crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT)
            .flat_map(|region| {
                [false, true].map(move |hospital| ProfileObservation {
                    region: region as u8,
                    bacteria: bacteria as u8,
                    hospital,
                    mask: genotype,
                })
            })
            .collect();
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xC1EA_5EED_00D1_5EA5,
            retention_key: 0xC1EA_5EED_00D1_5EA5,
        };
        // SAFETY: this test thread is the unique logical owner of
        // worker 0 for this fixture exchange phase; the single thread
        // sequences the whole phase.
        unsafe {
            shard
                .profile_exchange
                .synchronize_worker(0, observations, 1.0, 1.0, phase);
        }
        let context = shard.acquisition_population.context(person);
        // Both probabilities are constants for a fresh acquisition.
        // The shared clearance draw is stream-independent, so select a
        // day whose (seed, person, bacterium) identity lands in the
        // requested baseline-clear, treatment-clear, or survivor band.
        let baseline_probability = shard
            .microbiome_clearance_program
            .probability(bacteria, 0, 0);
        // Antibiotic clearance pressure for the susceptible incoming
        // genotype against the armed drug.
        let pair_potency_row = program.pair_potency()[bacteria * program.drug_count()..].as_ptr();
        let antibiotic_log_odds = microbiome_antibiotic_activity_from_mask(
            &program,
            pair_potency_row,
            shard.treatments.activity_exposures_for_person(person),
            bacteria,
            genotype,
        );
        assert!(
            antibiotic_log_odds > 0.0,
            "the susceptible genotype must face antibiotic clearance pressure"
        );
        let antibiotic_probability = microbiome_clearance_probability(
            program.bacteria_microbiome_clearance_base_log_odds()[bacteria],
            0,
            0,
            program.carriage_duration_log_odds_coefficient(),
            program.carriage_duration_max_log_odds_effect(),
            antibiotic_log_odds,
        );
        assert!(
            antibiotic_probability > baseline_probability && antibiotic_probability < 1.0,
            "the antibiotic gate must sit strictly inside (baseline, 1.0): baseline={baseline_probability} antibiotic={antibiotic_probability}"
        );
        let clearance_unit = |timestep: u64| {
            unit_f64(splitmix64(
                seed ^ timestep.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (shard.global_start as u64 + person as u64)
                        .wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x3C6E_F372_FE94_F82B,
            ))
        };
        let baseline_applies = shard.acquisition_clearance_lower_bound;
        assert!(baseline_applies);
        let timestep = (25_550u64..25_550 + 8_192)
            .find(|&timestep| {
                let unit = clearance_unit(timestep);
                match case {
                    ClearanceCase::Baseline => unit < baseline_probability,
                    ClearanceCase::Treatment => {
                        unit >= baseline_probability && unit < antibiotic_probability
                    }
                    ClearanceCase::Survivor => unit >= antibiotic_probability,
                }
            })
            .expect("a clearance-identity-matched timestep must exist");
        let inheritance_probability = shard
            .acquisition_program
            .microbiome_profile_inheritance_probability(bacteria, context.in_hospital, 1.0);
        let stream = (0u64..4_096)
            .find(|&stream| {
                unit_f64(splitmix64(stream ^ 0xA409_3822_299F_31D0)) < inheritance_probability
            })
            .expect("an inheritance-passing stream must exist");
        let event = AcquisitionEvent::new_for_test(person as u32, bacteria as u8, context, stream);
        // Direct proof the forced event reaches persistence sampling:
        // the sample is the planted genotype with persistence
        // provenance, so any rejection below happens after sampling.
        let (sampled_mask, sampled_from_local_persistence) =
            shard.sample_microbiome_acquisition_mask(event, context);
        assert!(sampled_from_local_persistence);
        assert_eq!(sampled_mask, genotype);
        shard.forced_microbiome_events_for_test = vec![event];
        shard.forced_infection_events_for_test = Vec::new();
        shard.daily_summary.begin_day(retained);
        let report = shard.apply_acquisition_events(timestep, seed);
        assert_eq!(report.microbiome.events, 1);
        assert_eq!(report.local_persistence_incorporations_infection, 0);
        let daily_b16 = retained
            .then(|| {
                shard
                    .daily_summary
                    .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage)
            })
            .unwrap_or(0);
        (shard, report, daily_b16, timestep, person, genotype)
    };

    for direct_commit in [false, true] {
        for case in [
            ClearanceCase::Baseline,
            ClearanceCase::Treatment,
            ClearanceCase::Survivor,
        ] {
            let (retained_shard, retained_report, retained_b16, retained_day, person, genotype) =
                run_case(case, direct_commit, true);
            let (
                ordinary_shard,
                ordinary_report,
                ordinary_b16,
                ordinary_day,
                ordinary_person,
                ordinary_genotype,
            ) = run_case(case, direct_commit, false);
            assert_eq!(retained_day, ordinary_day);
            assert_eq!(person, ordinary_person);
            assert_eq!(genotype, ordinary_genotype);

            assert_eq!(
                retained_report.local_persistence_sample_hits_carriage, 1,
                "retained {case:?} direct={direct_commit} samples exactly once at the v1 seam"
            );
            assert_eq!(
                retained_report.local_persistence_incorporations_carriage, 1,
                "retained {case:?} direct={direct_commit} exposes B16 before clearance"
            );
            assert_eq!(retained_b16, 1);
            assert_eq!(ordinary_b16, 0, "non-retained days do not retain Full B16");

            let (ordinary_hits, ordinary_incorporations, clearances, survives) = match case {
                ClearanceCase::Baseline => (0, 0, 1, false),
                ClearanceCase::Treatment => (1, 0, 1, false),
                ClearanceCase::Survivor => (1, 1, 0, true),
            };
            assert_eq!(
                ordinary_report.local_persistence_sample_hits_carriage,
                ordinary_hits,
                "observation-disabled {case:?} direct={direct_commit} preserves the prior sampling route"
            );
            assert_eq!(
                ordinary_report.local_persistence_incorporations_carriage, ordinary_incorporations,
                "observation-disabled {case:?} direct={direct_commit} preserves the prior report"
            );
            assert_eq!(retained_report.same_day_microbiome_clearances, clearances);
            assert_eq!(ordinary_report.same_day_microbiome_clearances, clearances);
            assert_eq!(retained_report.checksum, ordinary_report.checksum);
            if acquisition_diagnostic_checksum_enabled() {
                assert_ne!(
                    retained_report.checksum, 0,
                    "diagnostic checksum must be non-vacuous for {case:?} direct={direct_commit}"
                );
            }
            assert_eq!(
                capture_microbiome_route_projection(
                    &retained_shard,
                    person,
                    bacteria,
                    retained_day,
                ),
                capture_microbiome_route_projection(
                    &ordinary_shard,
                    person,
                    bacteria,
                    ordinary_day,
                ),
                "retained observation must not change {case:?} direct={direct_commit} state"
            );
            assert_eq!(
                retained_shard.microbiomes.contains(person, bacteria),
                survives
            );
            if survives {
                assert_eq!(retained_shard.microbiomes.mask(person, bacteria), genotype);
                assert_eq!(
                    retained_shard.microbiomes.acquired_day(person, bacteria),
                    retained_day as u32
                );
            }
        }
    }
}

#[test]
fn local_persistence_b16_counts_once_and_resets_on_next_day() {
    let (mut shard, program) =
        route_test_shard_with_local_persistence(8, FORCED_PERSISTENCE_PARAMS);
    shard.acquisition_events = true;
    shard.acquisition_direct_microbiome_commit_override_for_test = Some(false);
    plant_persistence_archive_grid(&mut shard, &program);
    shard.treatments.rebuild_activity_snapshot();
    let bacteria = (0..program.bacteria_count())
        .find(|&bacteria| {
            program.host_eligible_mechanism_mask(bacteria) != 0
                && (0..shard.people)
                    .filter(|&person| !shard.microbiomes.contains(person, bacteria))
                    .take(2)
                    .count()
                    == 2
        })
        .expect("fixture requires two non-carriers for a host-eligible bacterium");
    let people = (0..shard.people)
        .filter(|&person| !shard.microbiomes.contains(person, bacteria))
        .take(2)
        .collect::<Vec<_>>();
    let event_for = |person: usize| {
        let context = shard.acquisition_population.context(person);
        let inheritance_probability = shard
            .acquisition_program
            .microbiome_profile_inheritance_probability(bacteria, context.in_hospital, 1.0);
        let stream = (0u64..4_096)
            .find(|&stream| {
                unit_f64(splitmix64(stream ^ 0xA409_3822_299F_31D0)) < inheritance_probability
            })
            .expect("an inheritance-passing stream must exist");
        AcquisitionEvent::new_for_test(person as u32, bacteria as u8, context, stream)
    };
    let events = people.iter().copied().map(event_for).collect::<Vec<_>>();
    let seed = 0xB16B_16B1_6B16_B16Bu64;
    let day = 25_550u64;

    shard.forced_infection_events_for_test.clear();
    shard.forced_microbiome_events_for_test = vec![events[0]];
    shard.daily_summary.begin_day(true);
    let first = shard.apply_acquisition_events(day, seed);
    assert_eq!(first.local_persistence_sample_hits_carriage, 1);
    assert_eq!(first.local_persistence_incorporations_carriage, 1);
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        1
    );

    shard.daily_summary.begin_day(true);
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        0,
        "begin_day(t+1) resets the retained B16 cell"
    );
    shard.forced_microbiome_events_for_test = vec![events[1]];
    let second = shard.apply_acquisition_events(day + 1, seed);
    assert_eq!(second.local_persistence_sample_hits_carriage, 1);
    assert_eq!(second.local_persistence_incorporations_carriage, 1);
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        1,
        "the next-day event counts once, not cumulatively"
    );
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[test]
fn local_persistence_b16_native_observation_preserves_state_across_routes() {
    if !cross_group_geometric_avx512_available() {
        return;
    }

    const PEOPLE: usize = 4_096;
    const DAY: u64 = 25_550;
    const SEED: u64 = 0xB16B_16B1_6B16_B16B;
    let build = |canonical: bool, direct: bool, populated: bool, collect: bool| {
        let (mut shard, program) =
            route_test_shard_with_local_persistence(PEOPLE, FORCED_PERSISTENCE_PARAMS);
        shard.acquisition_events = true;
        shard.microbiome_clearance = true;
        shard.acquisition_clearance_lower_bound = true;
        shard.acquisition_canonical_group_snapshot = canonical;
        shard.acquisition_decomposition = true;
        shard.acquisition_native_traversal_avx512 = true;
        shard.acquisition_quad_traversal_avx512 = true;
        shard.acquisition_native_postprocess_avx512 = true;
        shard.acquisition_native_full_evaluation = false;
        shard.acquisition_direct_microbiome_commit_override_for_test = Some(direct);
        assert!(shard.profile_exchange.local_persistence_active());
        if populated {
            plant_persistence_archive_grid(&mut shard, &program);
            assert!(
                shard
                    .profile_exchange
                    .coverage_census()
                    .persistence_candidate_records
                    > 0
            );
        } else {
            assert_eq!(
                shard
                    .profile_exchange
                    .coverage_census()
                    .persistence_candidate_records,
                0
            );
        }
        shard.treatments.rebuild_activity_snapshot();
        shard.daily_summary.begin_day(collect);
        shard
            .daily_summary
            .prepare_current_drug_people(shard.treatments.current_people());
        shard
    };

    for canonical in [false, true] {
        for direct in [false, true] {
            for populated in [false, true] {
                for collect in [false, true] {
                    let mut observed = build(canonical, direct, populated, collect);
                    let observed_report = observed.apply_acquisition_events(DAY, SEED);
                    let mut ordinary = build(canonical, direct, populated, false);
                    let ordinary_report = ordinary.apply_acquisition_events(DAY, SEED);

                    assert_eq!(observed_report.scalar_postprocess_applies, 1);
                    assert_eq!(ordinary_report.scalar_postprocess_applies, 1);
                    assert_eq!(observed_report.native_full_evaluations, 0);
                    assert_eq!(ordinary_report.native_full_evaluations, 0);
                    assert_eq!(
                        observed
                            .acquisition_population
                            .canonical_microbiome_groups_enabled(),
                        canonical
                    );
                    assert_eq!(
                        ordinary
                            .acquisition_population
                            .canonical_microbiome_groups_enabled(),
                        canonical
                    );
                    assert_eq!(observed_report.microbiome, ordinary_report.microbiome);
                    assert_eq!(
                        observed_report.microbiome_treated_events,
                        ordinary_report.microbiome_treated_events
                    );
                    assert_eq!(
                        observed_report.treated_baseline_clearances,
                        ordinary_report.treated_baseline_clearances
                    );
                    assert_eq!(
                        observed_report.same_day_microbiome_clearances,
                        ordinary_report.same_day_microbiome_clearances
                    );
                    assert_eq!(
                        observed_report.same_day_treated_microbiome_clearances,
                        ordinary_report.same_day_treated_microbiome_clearances
                    );
                    assert_eq!(observed_report.checksum, ordinary_report.checksum);
                    assert_eq!(
                        capture_microbiome_route_projection(&observed, 0, 0, DAY),
                        capture_microbiome_route_projection(&ordinary, 0, 0, DAY),
                        "native retained observation changed state: canonical={canonical} direct={direct} populated={populated} collect={collect}"
                    );

                    let observed_b16 = collect
                        .then(|| {
                            observed.daily_summary.scalar_for_test(
                                DailyScalar::LocalPersistenceIncorporationsCarriage,
                            )
                        })
                        .unwrap_or(0);
                    let ordinary_b16 = 0;
                    if collect && populated {
                        assert!(
                            observed_report.local_persistence_sample_hits_carriage > 0,
                            "populated retained native route must exercise persistence sampling"
                        );
                        assert_eq!(
                            observed_report.local_persistence_incorporations_carriage,
                            observed_report.local_persistence_sample_hits_carriage
                        );
                        assert_eq!(
                            observed_b16,
                            observed_report.local_persistence_incorporations_carriage
                        );
                        assert_eq!(ordinary_b16, 0);
                    } else {
                        assert_eq!(
                            observed_report.local_persistence_sample_hits_carriage,
                            ordinary_report.local_persistence_sample_hits_carriage
                        );
                        assert_eq!(
                            observed_report.local_persistence_incorporations_carriage,
                            ordinary_report.local_persistence_incorporations_carriage
                        );
                        assert_eq!(observed_b16, ordinary_b16);
                    }
                }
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
fn local_persistence_b16_native_tagged_baseline_clearance_mutates_no_state() {
    if !cross_group_geometric_avx512_available() {
        return;
    }

    const PEOPLE: usize = 4_096;
    const DAY: u64 = 25_550;
    const SEED: u64 = 0xB16C_1EAA_5EED_0001;
    let (mut shard, program) =
        route_test_shard_with_local_persistence(PEOPLE, FORCED_PERSISTENCE_PARAMS);
    shard.acquisition_events = true;
    shard.microbiome_clearance = true;
    shard.acquisition_clearance_lower_bound = true;
    shard.acquisition_canonical_group_snapshot = true;
    shard.acquisition_decomposition = true;
    shard.acquisition_native_traversal_avx512 = true;
    shard.acquisition_quad_traversal_avx512 = true;
    shard.acquisition_native_postprocess_avx512 = true;
    shard.acquisition_native_full_evaluation = false;
    shard.acquisition_direct_microbiome_commit_override_for_test = Some(false);
    shard
        .microbiome_acquisition_clearance_probabilities
        .fill(1.0);
    plant_persistence_archive_grid(&mut shard, &program);
    shard.treatments.rebuild_activity_snapshot();
    shard.daily_summary.begin_day(true);
    shard
        .daily_summary
        .prepare_current_drug_people(shard.treatments.current_people());
    let before = capture_microbiome_route_projection(&shard, 0, 0, DAY);

    let report = shard.apply_acquisition_events(DAY, SEED);

    assert_eq!(report.scalar_postprocess_applies, 1);
    assert_eq!(report.native_full_evaluations, 0);
    assert!(shard
        .acquisition_population
        .canonical_microbiome_groups_enabled());
    assert!(report.microbiome.events > 0);
    assert_eq!(
        report.same_day_microbiome_clearances, report.microbiome.events,
        "probability-one native baseline clearance must clear every exact-accepted event"
    );
    assert!(report.local_persistence_sample_hits_carriage > 0);
    assert_eq!(
        report.local_persistence_incorporations_carriage,
        report.local_persistence_sample_hits_carriage
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::LocalPersistenceIncorporationsCarriage),
        report.local_persistence_incorporations_carriage
    );
    assert_eq!(
        capture_microbiome_route_projection(&shard, 0, 0, DAY),
        before,
        "C-tagged baseline-cleared observations must skip every carriage-state mutation"
    );
    if acquisition_diagnostic_checksum_enabled() {
        assert_ne!(report.checksum, 0);
    }
}

// Prevention must use the complete incoming genotype after sampling.
// Hold the person, therapy, prevention draw and existing microbiome
// mask fixed. The two persistence samples give opposite results.
// Therapy prevents the susceptible sample and permits the fully
// resistant one. Using the existing mask would erase this difference.

/// Chooses (bacterium, drug, m_susc, m_res): potency > 0.25 so level
/// 2.0 exceeds the 0.5 prevention-activity threshold; m_susc
/// host-eligible and NOT applicable to the drug (susceptible incoming);
/// m_res host-eligible, applicable, and resistant enough to defeat the
/// threshold (resistant incoming). Also requires positive carriage
/// inheritance probability at both strata and positive community
/// human-reservoir probability, so forced journeys cannot starve.
fn crossed_prevention_quadruple(
    program: &V3ScientificProgram,
    acquisition: &crate::engine_v3::acquisition::AcquisitionProgram,
) -> (usize, usize, usize, usize) {
    for bacteria in 0..program.bacteria_count() {
        let host = program.host_eligible_mechanism_mask(bacteria);
        if host == 0 {
            continue;
        }
        if acquisition.microbiome_profile_inheritance_probability(bacteria, false, 1.0) <= 0.0
            || acquisition.microbiome_profile_inheritance_probability(bacteria, true, 1.0) <= 0.0
            || acquisition.infection_human_reservoir_probability(bacteria, false) <= 0.0
        {
            continue;
        }
        let best_drug = (0..program.drug_count())
            .max_by(|&a, &b| {
                program.pair_potency()[program.pair_index(bacteria, a)]
                    .total_cmp(&program.pair_potency()[program.pair_index(bacteria, b)])
            })
            .expect("at least one drug");
        let potency = program.pair_potency()[program.pair_index(bacteria, best_drug)];
        if potency <= 0.25 {
            continue;
        }
        let resistance_needed = 1.0 - 0.25 / potency;
        for m_res in 0..program.mechanism_count() {
            if host & (1 << m_res) == 0
                || !program.mechanism_applies(m_res, bacteria, best_drug)
                || program.canonical_microbiome_resistance(bacteria, best_drug, 1 << m_res)
                    < resistance_needed
            {
                continue;
            }
            for m_susc in 0..program.mechanism_count() {
                if host & (1 << m_susc) == 0
                    || program.mechanism_applies(m_susc, bacteria, best_drug)
                {
                    continue;
                }
                return (bacteria, best_drug, m_susc, m_res);
            }
        }
    }
    panic!("fixture requires a crossed (bacterium, drug, mechanism) quadruple");
}

#[test]
fn local_persistence_prevention_evaluates_sampled_incoming_mask() {
    let (shard, program) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
    let (bacteria, drug, m_susc, m_res) =
        crossed_prevention_quadruple(&program, &shard.acquisition_program);
    let timestep = 25_550u64;
    let efficacy = program.antibiotic_infection_prevention_efficacy();
    let prevention_unit =
        |stream: u64| unit_f64(infection_prevention_drug_draw(stream, timestep, drug));
    let human_probability = |shard: &GenotypeShard| {
        shard
            .acquisition_program
            .infection_human_reservoir_probability(bacteria, false)
    };
    let streams = |shard: &GenotypeShard| {
        let human_probability = human_probability(shard);
        (
            (0u64..4_096)
                .find(|&stream| {
                    unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability
                        && prevention_unit(stream) < efficacy
                })
                .expect("a human-reservoir stream with a preventing draw"),
            (0u64..4_096)
                .find(|&stream| {
                    unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability
                        && prevention_unit(stream) >= efficacy
                })
                .expect("a human-reservoir stream without a preventing draw"),
        )
    };
    let run_case = |incoming_mask: u64, expect_prevented: bool| {
        let (mut shard, _) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
        // Person must not carry the bacterium: carrier inheritance
        // would add microbiome mechanisms to the incoming mask.
        let person = (0..shard.people)
            .find(|&person| !shard.microbiomes.contains(person, bacteria))
            .expect("fixture requires a non-carrier person");
        let _ = shard.treatments.start(person, drug, 0, 2.0);
        shard.treatments.rebuild_activity_snapshot();
        let observations: Vec<ProfileObservation> = (0..2)
            .map(|hospital| ProfileObservation {
                region: 0,
                bacteria: bacteria as u8,
                hospital: hospital != 0,
                mask: incoming_mask,
            })
            .collect();
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xB10C_A3D9_5EED_0001,
            retention_key: 0xB10C_A3D9_5EED_0001,
        };
        // SAFETY: this test thread is the unique logical owner of
        // worker 0 for this fixture exchange phase; the single thread
        // sequences the whole phase.
        unsafe {
            shard
                .profile_exchange
                .synchronize_worker(0, observations, 1.0, 1.0, phase);
        }
        let (preventing_stream, accepting_stream) = streams(&shard);
        let context = AcquisitionPersonContext::new(0, 0, false);
        let event = AcquisitionEvent::new_for_test(
            person as u32,
            bacteria as u8,
            context,
            preventing_stream,
        );
        let (any_mask, majority_mask, sampled_from_local_persistence) =
            shard.sample_infection_acquisition_masks(event, context, timestep);
        assert!(sampled_from_local_persistence);
        assert_eq!(
            any_mask, incoming_mask,
            "the incoming genotype is exactly the archived complete genotype"
        );
        assert_eq!(majority_mask, incoming_mask);
        assert_eq!(
            shard.current_antibiotics_prevent_infection(event, timestep, any_mask),
            expect_prevented,
            "the same therapy and draw must diverge only on the incoming genotype"
        );
        // Efficacy-draw leg: without a preventing draw even the
        // susceptible incoming genotype is accepted.
        let event_accept = AcquisitionEvent::new_for_test(
            person as u32,
            bacteria as u8,
            context,
            accepting_stream,
        );
        let (accept_mask, _, _) =
            shard.sample_infection_acquisition_masks(event_accept, context, timestep);
        assert!(
            !shard.current_antibiotics_prevent_infection(event_accept, timestep, accept_mask),
            "the efficacy draw gates prevention"
        );
    };
    // Susceptible incoming genotype: prevented (activity > 0.5).
    run_case(1u64 << m_susc, true);
    // Fully resistant incoming genotype: the same therapy and the same
    // kind of draw cannot reach the prevention threshold.
    run_case(1u64 << m_res, false);
}

/// OSE-011 regression: the acquisition-prevention gate must evaluate
/// CURRENT courses only (official v1 `cur_use_drug` guard, cleared by
/// `stop_drug_course` before the same-day gate). A stopped course whose
/// residual level is still positive in the activity snapshot is not
/// current therapy and must not prevent acquisition. Fails before the
/// OSE-011 repair (the gate then saw the residual record).
#[test]
fn prevention_gate_ignores_stopped_course_residual() {
    let (mut shard, program) =
        route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
    let (bacteria, drug, m_susc, _m_res) =
        crossed_prevention_quadruple(&program, &shard.acquisition_program);
    let person = (0..shard.people)
        .find(|&person| !shard.microbiomes.contains(person, bacteria))
        .expect("fixture requires a non-carrier person");
    let timestep = 25_550u64;
    let efficacy = program.antibiotic_infection_prevention_efficacy();
    let stream = (0u64..4_096)
        .find(|&stream| unit_f64(infection_prevention_drug_draw(stream, timestep, drug)) < efficacy)
        .expect("a preventing draw stream");
    let context = AcquisitionPersonContext::new(0, 0, false);
    let event = AcquisitionEvent::new_for_test(person as u32, bacteria as u8, context, stream);
    let incoming_mask = 1u64 << m_susc;

    // Positive control: an active susceptible-effective course prevents.
    let _ = shard.treatments.start(person, drug, 0, 2.0);
    shard.treatments.rebuild_activity_snapshot();
    assert!(
        shard.current_antibiotics_prevent_infection(event, timestep, incoming_mask),
        "an active susceptible-effective course must prevent acquisition"
    );

    // Stop the course: the record keeps its residual level in the
    // activity snapshot (by design, for applied-activity uses), but the
    // current mask bit is cleared.
    let _ = shard.treatments.stop(person, drug);
    shard.treatments.rebuild_activity_snapshot();
    assert!(
        shard
            .treatments
            .activity_exposures_for_person(person)
            .iter()
            .any(|exposure| exposure.drug as usize == drug && exposure.level > 0.5),
        "the stopped course must still be present with positive residual level"
    );
    assert!(
        !shard.treatments.has_current_drug(person, drug),
        "the stopped course is no longer current"
    );
    assert!(
        !shard.current_antibiotics_prevent_infection(event, timestep, incoming_mask),
        "a stopped course's residual level must not prevent acquisition (official v1 cur_use_drug semantics)"
    );
}

#[test]
fn acq14_per_drug_law_is_keyed_order_invariant_and_rejects_one_event_mutation() {
    let (mut shard, program) = route_test_shard(4);
    let bacteria = (0..program.bacteria_count())
        .find(|&bacteria| {
            (0..program.drug_count())
                .filter(|&drug| {
                    infection_prevention_activity_qualifies(
                        program.pair_potency()[program.pair_index(bacteria, drug)],
                        2.0,
                        0.0,
                    )
                })
                .take(3)
                .count()
                == 3
        })
        .expect("fixture requires a bacterium with three qualifying drugs");
    let drugs = (0..program.drug_count())
        .filter(|&drug| {
            infection_prevention_activity_qualifies(
                program.pair_potency()[program.pair_index(bacteria, drug)],
                2.0,
                0.0,
            )
        })
        .take(3)
        .collect::<Vec<_>>();
    assert_eq!(drugs.len(), 3);
    let person = 0usize;
    let timestep = 25_550u64;
    let efficacy = program.antibiotic_infection_prevention_efficacy();
    let stream = (0u64..65_536)
        .find(|&stream| {
            let event_draw = infection_prevention_event_draw(stream, timestep, true)
                .expect("qualified event has one draw");
            let first_drug_draw = infection_prevention_drug_draw(stream, timestep, drugs[0]);
            let second_drug_draw = infection_prevention_drug_draw(stream, timestep, drugs[1]);
            unit_f64(event_draw) >= efficacy
                && unit_f64(first_drug_draw) >= efficacy
                && unit_f64(second_drug_draw) < efficacy
        })
        .expect("fixture requires event and first-drug failure followed by second-drug success");
    let context = AcquisitionPersonContext::new(0, 0, false);
    let event = AcquisitionEvent::new_for_test(person as u32, bacteria as u8, context, stream);

    shard.treatments.rebuild_activity_snapshot();
    assert!(
        !shard.current_antibiotics_prevent_infection(event, timestep, 0),
        "k=0 consumes no draw and cannot prevent"
    );
    assert!(unit_f64(infection_prevention_event_draw(stream, timestep, true).unwrap()) >= efficacy);
    assert!(unit_f64(infection_prevention_drug_draw(stream, timestep, drugs[0])) >= efficacy);
    assert!(unit_f64(infection_prevention_drug_draw(stream, timestep, drugs[1])) < efficacy);
    for (index, &drug) in drugs.iter().enumerate() {
        let _ = shard.treatments.start(person, drug, 0, 2.0);
        shard.treatments.rebuild_activity_snapshot();
        assert_eq!(
            infection_prevention_drug_draw(stream, timestep, drug),
            splitmix64(
                stream
                    ^ timestep.wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (drug as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ 0xBB67_AE85_84CA_A73B
            ),
            "drug-keyed draw must match the independently stated key"
        );
        let expected = drugs[..=index].iter().any(|&candidate| {
            unit_f64(infection_prevention_drug_draw(stream, timestep, candidate)) < efficacy
        });
        assert_eq!(
            shard.current_antibiotics_prevent_infection(event, timestep, 0),
            expected,
            "k={} must implement the union of canonical drug-keyed draws",
            index + 1
        );
    }

    // Starting the same three qualifying drugs in reverse order cannot
    // affect qualification or any canonical drug-keyed draw.
    let (mut reversed, _) = route_test_shard(4);
    assert_eq!(reversed.treatments.current_mask(person), 0);
    for &drug in drugs.iter().rev() {
        let _ = reversed.treatments.start(person, drug, 0, 2.0);
    }
    reversed.treatments.rebuild_activity_snapshot();
    assert_eq!(
        shard.current_antibiotics_prevent_infection(event, timestep, 0),
        reversed.current_antibiotics_prevent_infection(event, timestep, 0)
    );
}

#[test]
fn acq14_activity_threshold_is_strict_on_the_f64_lattice() {
    let below = f64::from_bits(0.5f64.to_bits() - 1);
    let equal = 0.5f64;
    let above = f64::from_bits(0.5f64.to_bits() + 1);
    assert!(!infection_prevention_activity_qualifies(1.0, below, 0.0));
    assert!(!infection_prevention_activity_qualifies(1.0, equal, 0.0));
    assert!(infection_prevention_activity_qualifies(1.0, above, 0.0));
    assert!(!infection_prevention_activity_qualifies(1.0, 1.0, 0.5));
}

// At application, hold the person, drug, bacterium and prevention draw
// fixed. Therapy blocks the susceptible incoming persistence sample
// before incorporation. The resistant sample is incorporated once.
// The forced events require no search over seeds or days.
#[test]
fn local_persistence_prevention_rejects_sampled_genotype_at_apply_seam() {
    let (shard, program) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
    let (bacteria, drug, m_susc, m_res) =
        crossed_prevention_quadruple(&program, &shard.acquisition_program);
    #[cfg(feature = "v3-b17-mode-observer")]
    assert!(
        shard
            .testing_program
            .serious_marker_drug_index(bacteria)
            .is_some(),
        "the prevention observer fixture needs a marker-eligible bacterium"
    );
    let timestep = 25_550u64;
    let seed = 0xA17E_5EEDu64;
    let efficacy = program.antibiotic_infection_prevention_efficacy();
    let prevention_unit =
        |stream: u64| unit_f64(infection_prevention_drug_draw(stream, timestep, drug));
    let run_case = |incoming_mask: u64, expect_prevented: bool| {
        let (mut shard, _) = route_test_shard_with_local_persistence(4, FORCED_PERSISTENCE_PARAMS);
        shard.acquisition_events = true;
        let person = (0..shard.people)
            .find(|&person| {
                !shard.microbiomes.contains(person, bacteria)
                    && !shard.acquisition_population.is_infected(bacteria, person)
            })
            .expect("fixture requires a non-carrier, non-infected person");
        let _ = shard.treatments.start(person, drug, 0, 2.0);
        shard.treatments.rebuild_activity_snapshot();
        let observations: Vec<ProfileObservation> = (0
            ..crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT)
            .flat_map(|region| {
                [false, true].map(move |hospital| ProfileObservation {
                    region: region as u8,
                    bacteria: bacteria as u8,
                    hospital,
                    mask: incoming_mask,
                })
            })
            .collect();
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xB10C_A3D9_5EED_0002,
            retention_key: 0xB10C_A3D9_5EED_0002,
        };
        // SAFETY: this test thread is the unique logical owner of
        // worker 0 for this fixture exchange phase; the single thread
        // sequences the whole phase.
        unsafe {
            shard
                .profile_exchange
                .synchronize_worker(0, observations, 1.0, 1.0, phase);
        }
        let human_probability = shard
            .acquisition_program
            .infection_human_reservoir_probability(bacteria, false);
        let stream = (0u64..4_096)
            .find(|&stream| {
                unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability
                    && prevention_unit(stream) < efficacy
            })
            .expect("a human-reservoir stream with a preventing draw");
        let context = shard.acquisition_population.context(person);
        shard.forced_microbiome_events_for_test = Vec::new();
        shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
            person as u32,
            bacteria as u8,
            context,
            stream,
        )];
        #[cfg(feature = "v3-b17-mode-observer")]
        let b17_exchange = enable_route_test_b17_observer(&mut shard, 1);
        shard.daily_summary.begin_day(false);
        #[cfg(feature = "v3-b17-mode-observer")]
        shard.capture_b17_mode_pre_rule_stock(0);
        let report = shard.apply_acquisition_events(timestep, seed);
        #[cfg(feature = "v3-b17-mode-observer")]
        {
            shard.b17_mode_observer.finish_day(0);
            let b17_report = b17_exchange.finish(1);
            assert_eq!(
                b17_report.b17_eligible_for_test().full_horizon_sum,
                u64::from(!expect_prevented),
                "the observer counts only the acquisition that reaches commit"
            );
        }
        assert_eq!(report.infection.events, 1);
        assert_eq!(report.local_persistence_incorporations_carriage, 0);
        if expect_prevented {
            assert_eq!(
                report.infection_prevented, 1,
                "the susceptible incoming genotype must be prevented"
            );
            assert_eq!(
                report.local_persistence_incorporations_infection, 0,
                "rejection reports no incorporation"
            );
        } else {
            assert_eq!(
                report.infection_prevented, 0,
                "the resistant incoming genotype defeats the same therapy"
            );
            assert_eq!(
                report.local_persistence_incorporations_infection, 1,
                "acceptance commits exactly once"
            );
        }
    };
    run_case(1u64 << m_susc, true);
    run_case(1u64 << m_res, false);
}

// Follow the persistence parameters from `GlobalScalars` through
// `AcquisitionProgram` to `ProfileReservoirExchange`. Check the official
// defaults, enable threshold, accepted mass and cap values, and absence
// of the retired flat-probability key.
#[test]
fn local_persistence_config_path_binds_official_defaults_and_domain() {
    use crate::engine_v3::profile_reservoir::LocalPersistenceParams;
    // Real default store: exact official defaults reach the typed
    // program and the exchange.
    let program = crate::engine_v3::acquisition::AcquisitionProgram::from_default_store();
    assert_eq!(
        program.local_persistence_params(),
        LocalPersistenceParams::OFFICIAL_DEFAULT
    );
    assert!(program.local_persistence_active());
    let runtime = GenotypeEpochRuntime::new(GenotypeEpochRuntimeConfig {
        people: 64,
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
    });
    assert_eq!(
        runtime.profile_exchange.local_persistence_params_for_test(),
        LocalPersistenceParams::OFFICIAL_DEFAULT,
        "GlobalScalars defaults must reach the exchange unchanged"
    );
    // Parse domain through the test seam: enable = value > 0.5, mass
    // `.max(0.0)`, cap `.clamp(0.0, 1.0)` — exactly the official
    // `13e99a3` domain, including its NaN edge.
    let base = crate::config::PARAMETERS.clone();
    let parsed = crate::config::global_scalars_from_map_for_test(&base);
    assert!(parsed.local_mechanism_persistence_enabled);
    assert_eq!(
        parsed.local_mechanism_persistence_virtual_profile_mass,
        10.0
    );
    assert_eq!(
        parsed.local_mechanism_persistence_max_sampling_probability,
        0.10
    );
    let with = |pairs: &[(&str, f64)]| {
        let mut map = crate::config::PARAMETERS.clone();
        for (key, value) in pairs {
            map.insert(key.to_string(), *value);
        }
        crate::config::global_scalars_from_map_for_test(&map)
    };
    assert!(
        !with(&[("local_mechanism_persistence_enabled", 0.5)]).local_mechanism_persistence_enabled,
        "0.5 is below the enable threshold"
    );
    assert!(
        with(&[("local_mechanism_persistence_enabled", 0.5001)])
            .local_mechanism_persistence_enabled
    );
    assert_eq!(
        with(&[("local_mechanism_persistence_virtual_profile_mass", -3.0)])
            .local_mechanism_persistence_virtual_profile_mass,
        0.0,
        "mass clamps to zero from below"
    );
    assert_eq!(
        with(&[("local_mechanism_persistence_max_sampling_probability", -0.5)])
            .local_mechanism_persistence_max_sampling_probability,
        0.0
    );
    assert_eq!(
        with(&[("local_mechanism_persistence_max_sampling_probability", 1.7)])
            .local_mechanism_persistence_max_sampling_probability,
        1.0
    );
    assert!(with(&[(
        "local_mechanism_persistence_max_sampling_probability",
        f64::NAN
    )])
    .local_mechanism_persistence_max_sampling_probability
    .is_nan());
    // The retired flat-probability key stays absent; binding it has no
    // effect on the typed parameters.
    let retired = with(&[(
        "local_mechanism_persistence_reactivation_probability",
        0.001,
    )]);
    assert_eq!(
        retired.local_mechanism_persistence_virtual_profile_mass, 10.0,
        "the retired key must not feed the typed parameters"
    );
    assert_eq!(
        retired.local_mechanism_persistence_max_sampling_probability,
        0.10
    );
}

// The native full-evaluation guard and the sampler both use the
// compiled acquisition program's persistence parameters. Read the
// kernel-result counter to check which route actually ran.
#[test]
fn local_persistence_route_guard_follows_exchange_state() {
    let native_full_possible = cfg!(feature = "v3-native-full-acquisition-evaluation")
        && cross_group_geometric_avx512_available();
    let base_config = || GenotypeEpochRuntimeConfig {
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
        passes: 3,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let mode = ExchangeModeOverride {
        lookahead: false,
        partitioned_summary: true,
        ratchet_writer_moved_for_test: false,
    };
    let store_with = |pairs: &[(&str, f64)]| {
        let mut map = crate::config::PARAMETERS.clone();
        for (key, value) in pairs {
            map.insert(key.to_string(), *value);
        }
        crate::config::parameter_store_from_map_for_test(&map)
    };
    // Disabled at the configuration source: production-representable,
    // program and exchange must agree, and native full evaluation must
    // actually be entered where the feature and hardware allow it.
    let disabled_store = store_with(&[("local_mechanism_persistence_enabled", 0.0)]);
    let mut runtime = GenotypeEpochRuntime::new_with_acquisition_store_for_test(
        base_config(),
        mode,
        &disabled_store,
    );
    assert_eq!(
        runtime.profile_exchange.local_persistence_params_for_test(),
        crate::engine_v3::acquisition::AcquisitionProgram::from_store(&disabled_store)
            .local_persistence_params(),
        "exchange parameters must equal the compiled program parameters (disabled)"
    );
    assert!(!runtime.profile_exchange.local_persistence_active());
    let report = runtime.run(run_config());
    assert_eq!(report.local_persistence_sample_hits_carriage, 0);
    assert_eq!(report.local_persistence_sample_hits_infection, 0);
    assert_eq!(report.local_persistence_incorporations_carriage, 0);
    assert_eq!(report.local_persistence_incorporations_infection, 0);
    if native_full_possible {
        assert!(
            report.acquisition_native_full_evaluation_applies > 0,
            "native full evaluation must actually be entered when persistence is disabled"
        );
    } else {
        assert_eq!(report.acquisition_native_full_evaluation_applies, 0);
    }
    // Official-default enabled: the retained scalar route, with the
    // production default-store construction path.
    let mut runtime = GenotypeEpochRuntime::new_with_exchange_mode_for_test(base_config(), mode);
    assert_eq!(
        runtime.profile_exchange.local_persistence_params_for_test(),
        crate::engine_v3::acquisition::AcquisitionProgram::from_default_store()
            .local_persistence_params(),
        "exchange parameters must equal the compiled program parameters (official default)"
    );
    assert!(runtime.profile_exchange.local_persistence_active());
    let report = runtime.run(run_config());
    assert_eq!(
        report.acquisition_native_full_evaluation_applies, 0,
        "a persistence-active exchange must hold the scalar route"
    );
    assert!(
        report.local_persistence_sample_hits_carriage
            >= report.local_persistence_incorporations_carriage
            && report.local_persistence_sample_hits_infection
                >= report.local_persistence_incorporations_infection,
        "hits must bound accepted incorporations"
    );
    // Enabled and guaranteed-startup-empty (CurrentDemography seeds no
    // compartments): zero startup census, the scalar route held, and
    // the archive demonstrably populates during the run
    // (startup-empty -> populated, not empty throughout).
    let empty_config = || GenotypeEpochRuntimeConfig {
        people: 32_768,
        initialization: GenotypeEpochInitialization::CurrentDemography { seed: 0xC0DD_E5EED },
        ..base_config()
    };
    let empty_run_config = || GenotypeEpochRunConfig {
        passes: 10,
        ..run_config()
    };
    let mut runtime = GenotypeEpochRuntime::new_with_exchange_mode_for_test(empty_config(), mode);
    let startup_census = runtime.profile_exchange.coverage_census();
    assert_eq!(
        startup_census.established_mechanism_cells, 0,
        "guaranteed-startup-empty must start with zero established cells"
    );
    assert_eq!(startup_census.persistence_candidate_records, 0);
    let report = runtime.run(empty_run_config());
    assert_eq!(
        report.acquisition_native_full_evaluation_applies, 0,
        "a startup-empty but persistence-active exchange must hold the scalar route"
    );
    let post_census = runtime.profile_exchange.coverage_census();
    assert!(
        post_census.established_mechanism_cells > 0
            && post_census.persistence_candidate_records > 0,
        "startup-empty -> populated: the archive must populate during the run"
    );
    assert!(
        report.local_persistence_sample_hits_carriage
            >= report.local_persistence_incorporations_carriage
            && report.local_persistence_sample_hits_infection
                >= report.local_persistence_incorporations_infection
    );
    // Enabled and populated at startup: the same scalar route, still
    // observed from the actual-route counter.
    let mut runtime = GenotypeEpochRuntime::new_with_exchange_mode_for_test(base_config(), mode);
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xAC41_5EED_00D1_5EA5,
        retention_key: 0xAC41_5EED_00D1_5EA5,
    };
    let observations: Vec<ProfileObservation> = (0..crate::simulation::population::BACTERIA_LIST
        .len())
        .flat_map(|bacteria| {
            (0..crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT).flat_map(
                move |region| {
                    [false, true].map(move |hospital| ProfileObservation {
                        region: region as u8,
                        bacteria: bacteria as u8,
                        hospital,
                        mask: 0b1,
                    })
                },
            )
        })
        .collect();
    std::thread::scope(|scope| {
        for worker in 0..4usize {
            let exchange = Arc::clone(&runtime.profile_exchange);
            let observations = observations.clone();
            scope.spawn(move || {
                // SAFETY: each spawned thread is the unique logical
                // owner of its worker slot for this plant phase; the
                // scope join closes the phase lifetime.
                unsafe {
                    exchange.synchronize_worker(worker, observations, 1.0, 1.0, phase);
                }
            });
        }
    });
    assert!(
        runtime
            .profile_exchange
            .coverage_census()
            .persistence_candidate_records
            > 0,
        "the populated case must start with a nonempty archive"
    );
    let report = runtime.run(run_config());
    assert_eq!(
        report.acquisition_native_full_evaluation_applies, 0,
        "a populated persistence-active exchange must hold the scalar route"
    );
    assert!(
        report.local_persistence_sample_hits_carriage > 0,
        "the populated case must produce persistence sample hits"
    );
    assert!(
        report.local_persistence_sample_hits_carriage
            >= report.local_persistence_incorporations_carriage
            && report.local_persistence_sample_hits_infection
                >= report.local_persistence_incorporations_infection
    );
    // The matched-input boundary rejects a NaN cap before any compiled
    // program or exchange can observe it. The lower-level typed parser
    // still handles NaN defensively, but it is no longer a
    // production-representable injected configuration.
    let mut nan_map = crate::config::PARAMETERS.clone();
    nan_map.insert(
        "local_mechanism_persistence_max_sampling_probability".to_string(),
        f64::NAN,
    );
    let nan_error = crate::config::ParameterStore::try_from_matched_baseline_entries(
        nan_map.into_iter(),
        crate::config::STRING_PARAMETERS
            .iter()
            .map(|(name, value)| (name.clone(), value.clone())),
        crate::config::DRUG_INTRODUCTION_DATES
            .iter()
            .map(|(name, day)| ((*name).to_string(), *day)),
    )
    .expect_err("a NaN cap must fail before compilation");
    assert!(matches!(
        nan_error,
        crate::config::MatchedBaselineInputError::NonFiniteNumeric { name, .. }
            if name == "local_mechanism_persistence_max_sampling_probability"
    ));
    // Zero-cap coherence: the gate is truly closed, so the guard is
    // not conservatively active.
    let zero_cap_store =
        store_with(&[("local_mechanism_persistence_max_sampling_probability", 0.0)]);
    let mut runtime = GenotypeEpochRuntime::new_with_acquisition_store_for_test(
        base_config(),
        mode,
        &zero_cap_store,
    );
    assert!(!runtime.profile_exchange.local_persistence_active());
    let report = runtime.run(run_config());
    assert_eq!(report.local_persistence_sample_hits_carriage, 0);
    assert_eq!(report.local_persistence_sample_hits_infection, 0);
    if native_full_possible {
        assert!(report.acquisition_native_full_evaluation_applies > 0);
    } else {
        assert_eq!(report.acquisition_native_full_evaluation_applies, 0);
    }
    // Zero-mass coherence: the same truly-closed gate semantics
    // through the production store path — inactive guard, zero hits
    // and zero incorporations in both compartments, and native full
    // evaluation entered where the feature and hardware allow it.
    let zero_mass_store = store_with(&[("local_mechanism_persistence_virtual_profile_mass", 0.0)]);
    let mut runtime = GenotypeEpochRuntime::new_with_acquisition_store_for_test(
        base_config(),
        mode,
        &zero_mass_store,
    );
    assert!(!runtime.profile_exchange.local_persistence_active());
    let report = runtime.run(run_config());
    assert_eq!(report.local_persistence_sample_hits_carriage, 0);
    assert_eq!(report.local_persistence_sample_hits_infection, 0);
    assert_eq!(report.local_persistence_incorporations_carriage, 0);
    assert_eq!(report.local_persistence_incorporations_infection, 0);
    if native_full_possible {
        assert!(
            report.acquisition_native_full_evaluation_applies > 0,
            "native full evaluation must be entered when the gate is truly closed"
        );
    } else {
        assert_eq!(report.acquisition_native_full_evaluation_applies, 0);
    }
}

/// This ignored diagnostic compares v3 routes under an acquisition-heavy
/// workload. The disabled case changes the parameter store at its source.
/// Enabled cases use the default store. The kernel-result counter records
/// which route actually ran.
///
/// The probe can expose an obvious bottleneck in acquisition or persistence.
/// Its scope excludes calibration, antibiotic-policy runs, v1 comparisons,
/// whole-model throughput, release benchmarks and peak performance.
#[test]
#[ignore]
fn k3_009_acquisition_route_probe() {
    let worker_count = 8usize;
    let base_config = |initialization: GenotypeEpochInitialization| GenotypeEpochRuntimeConfig {
        people: 100_000,
        worker_count,
        initialization,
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
        passes: 20,
        epoch_start: 25_550,
        seed: 0xA17E_5EED_D15E_A5E5,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let mode = ExchangeModeOverride {
        lookahead: true,
        partitioned_summary: true,
        ratchet_writer_moved_for_test: false,
    };
    let plant_runtime_archive_grid = |runtime: &GenotypeEpochRuntime| {
        let observations: Vec<ProfileObservation> =
            (0..crate::simulation::population::BACTERIA_LIST.len())
                .flat_map(|bacteria| {
                    (0..crate::engine_v3::profile_reservoir::PROFILE_RESERVOIR_REGION_COUNT)
                        .flat_map(move |region| {
                            [false, true].map(move |hospital| ProfileObservation {
                                region: region as u8,
                                bacteria: bacteria as u8,
                                hospital,
                                mask: 0b1,
                            })
                        })
                })
                .collect();
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xAC41_5EED_00D1_5EA5,
            retention_key: 0xAC41_5EED_00D1_5EA5,
        };
        std::thread::scope(|scope| {
            for worker in 0..worker_count {
                let exchange = Arc::clone(&runtime.profile_exchange);
                let observations = observations.clone();
                scope.spawn(move || {
                    // SAFETY: each spawned thread is the unique logical
                    // owner of its worker slot for this plant phase;
                    // the scope join closes the phase lifetime.
                    unsafe {
                        exchange.synchronize_worker(worker, observations, 1.0, 1.0, phase);
                    }
                });
            }
        });
    };
    eprintln!(
        "Acquisition route probe build: native-c-kernels={} native-full-acquisition={}",
        cfg!(feature = "native-c-kernels"),
        cfg!(feature = "v3-native-full-acquisition-evaluation")
    );
    let disabled_store = {
        let mut map = crate::config::PARAMETERS.clone();
        map.insert("local_mechanism_persistence_enabled".to_string(), 0.0);
        crate::config::parameter_store_from_map_for_test(&map)
    };
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Scenario {
        Disabled,
        StartupEmpty,
        Populated,
    }
    impl Scenario {
        fn name(self) -> &'static str {
            match self {
                Scenario::Disabled => "persistence-disabled",
                Scenario::StartupEmpty => "official-default-startup-empty",
                Scenario::Populated => "official-default-populated",
            }
        }
    }
    #[derive(Default)]
    struct CaseReport {
        wall: std::time::Duration,
        acquisition: std::time::Duration,
        microb_gen: std::time::Duration,
        microb_eval: std::time::Duration,
        native_full_applies: u64,
        microbiome_events: u64,
        infection_events: u64,
        hits_carriage: u64,
        hits_infection: u64,
        incorp_carriage: u64,
        incorp_infection: u64,
        startup_established: u64,
        startup_candidates: u64,
        post_established: u64,
        post_candidates: u64,
    }
    let run_scenario = |scenario: Scenario| {
        let native_full_possible = cfg!(feature = "v3-native-full-acquisition-evaluation")
            && cross_group_geometric_avx512_available();
        let demography = GenotypeEpochInitialization::CurrentDemography { seed: 0xC0DD_E5EED };
        let mut runtime = match scenario {
            Scenario::Disabled => GenotypeEpochRuntime::new_with_acquisition_store_for_test(
                base_config(demography),
                mode,
                &disabled_store,
            ),
            Scenario::StartupEmpty => {
                GenotypeEpochRuntime::new_with_exchange_mode_for_test(base_config(demography), mode)
            }
            Scenario::Populated => {
                GenotypeEpochRuntime::new_with_exchange_mode_for_test(base_config(demography), mode)
            }
        };
        if scenario == Scenario::Populated {
            plant_runtime_archive_grid(&runtime);
        }
        let startup_census = runtime.profile_exchange.coverage_census();
        if scenario == Scenario::StartupEmpty {
            assert_eq!(
                startup_census.established_mechanism_cells, 0,
                "guaranteed-startup-empty: zero established cells before the measured run"
            );
            assert_eq!(
                startup_census.persistence_candidate_records, 0,
                "guaranteed-startup-empty: zero candidate records before the measured run"
            );
        }
        if scenario == Scenario::Populated {
            assert!(
                startup_census.persistence_candidate_records > 0,
                "the populated case must start with a nonempty archive"
            );
        }
        let start = std::time::Instant::now();
        let report = runtime.run(run_config());
        let wall = start.elapsed();
        let stage = |select: fn(&GenotypeEpochWorkerReport) -> std::time::Duration| {
            report.workers.iter().map(select).max().unwrap_or_default()
        };
        let acquisition = stage(|worker| worker.acquisition_elapsed);
        let microb_gen = stage(|worker| worker.acquisition_microbiome_generation_elapsed);
        let microb_eval = stage(|worker| worker.acquisition_microbiome_evaluation_elapsed);
        assert!(
            wall > std::time::Duration::ZERO
                && acquisition > std::time::Duration::ZERO
                && microb_gen > std::time::Duration::ZERO
                && microb_eval > std::time::Duration::ZERO,
            "fine-grained timing must be enabled and populated"
        );
        let post_census = runtime.profile_exchange.coverage_census();
        // Expected actual-route count in EVERY repetition: 8 workers x
        // 20 passes = 160 apply invocations, all full-evaluated when
        // disabled; zero whenever persistence can fire.
        if native_full_possible {
            assert_eq!(
                report.acquisition_native_full_evaluation_applies,
                match scenario {
                    Scenario::Disabled => 160,
                    Scenario::StartupEmpty | Scenario::Populated => 0,
                },
                "actual route count must match the expected full-evaluation entries"
            );
        } else {
            assert_eq!(report.acquisition_native_full_evaluation_applies, 0);
        }
        if scenario == Scenario::StartupEmpty {
            assert!(
                post_census.established_mechanism_cells > 0
                    && post_census.persistence_candidate_records > 0,
                "startup-empty -> populated requires a nonzero post census"
            );
        }
        assert!(
            report.local_persistence_sample_hits_carriage
                >= report.local_persistence_incorporations_carriage
                && report.local_persistence_sample_hits_infection
                    >= report.local_persistence_incorporations_infection,
            "hits must bound accepted incorporations in every repetition"
        );
        if scenario == Scenario::Disabled {
            assert_eq!(report.local_persistence_sample_hits_carriage, 0);
            assert_eq!(report.local_persistence_sample_hits_infection, 0);
            assert_eq!(report.local_persistence_incorporations_carriage, 0);
            assert_eq!(report.local_persistence_incorporations_infection, 0);
        }
        CaseReport {
            wall,
            acquisition,
            microb_gen,
            microb_eval,
            native_full_applies: report.acquisition_native_full_evaluation_applies,
            microbiome_events: report.microbiome_acquisition_events,
            infection_events: report.infection_acquisition_events,
            hits_carriage: report.local_persistence_sample_hits_carriage,
            hits_infection: report.local_persistence_sample_hits_infection,
            incorp_carriage: report.local_persistence_incorporations_carriage,
            incorp_infection: report.local_persistence_incorporations_infection,
            startup_established: startup_census.established_mechanism_cells,
            startup_candidates: startup_census.persistence_candidate_records,
            post_established: post_census.established_mechanism_cells,
            post_candidates: post_census.persistence_candidate_records,
        }
    };
    use Scenario::{Disabled, Populated, StartupEmpty};
    let permutations: [[Scenario; 3]; 6] = [
        [Disabled, StartupEmpty, Populated],
        [Disabled, Populated, StartupEmpty],
        [StartupEmpty, Disabled, Populated],
        [StartupEmpty, Populated, Disabled],
        [Populated, Disabled, StartupEmpty],
        [Populated, StartupEmpty, Disabled],
    ];
    let mut reports: [Vec<CaseReport>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (round, order) in permutations.iter().enumerate() {
        for scenario in order {
            let case_idx = match scenario {
                Disabled => 0,
                StartupEmpty => 1,
                Populated => 2,
            };
            let report = run_scenario(*scenario);
            eprintln!(
                "Acquisition route probe [{}] round{round}: wall={:?} acquisition={:?} microb_gen={:?} microb_eval={:?} native_full_applies={} events={}/{} hits={}/{} incorp={}/{} established:{}->{} candidates:{}->{}",
                scenario.name(),
                report.wall,
                report.acquisition,
                report.microb_gen,
                report.microb_eval,
                report.native_full_applies,
                report.microbiome_events,
                report.infection_events,
                report.hits_carriage,
                report.hits_infection,
                report.incorp_carriage,
                report.incorp_infection,
                report.startup_established,
                report.post_established,
                report.startup_candidates,
                report.post_candidates,
            );
            reports[case_idx].push(report);
        }
    }
    let summarize = |values: &mut [std::time::Duration]| {
        values.sort();
        let median = (values[2] + values[3]) / 2;
        (median, values[0], values[values.len() - 1])
    };
    for (case_idx, scenario) in [Disabled, StartupEmpty, Populated].iter().enumerate() {
        let case_reports = &mut reports[case_idx];
        assert_eq!(
            case_reports.len(),
            permutations.len(),
            "every scenario must run once per permutation"
        );
        // Counts are deterministic across repetitions of one scenario;
        // assert exact replay rather than summarizing first/last only.
        let first = &case_reports[0];
        for report in case_reports.iter() {
            assert_eq!(
                (
                    report.native_full_applies,
                    report.microbiome_events,
                    report.infection_events,
                    report.hits_carriage,
                    report.hits_infection,
                    report.incorp_carriage,
                    report.incorp_infection,
                    report.startup_established,
                    report.startup_candidates,
                    report.post_established,
                    report.post_candidates,
                ),
                (
                    first.native_full_applies,
                    first.microbiome_events,
                    first.infection_events,
                    first.hits_carriage,
                    first.hits_infection,
                    first.incorp_carriage,
                    first.incorp_infection,
                    first.startup_established,
                    first.startup_candidates,
                    first.post_established,
                    first.post_candidates,
                ),
                "route/census/count evidence must be identical across repetitions of {}",
                scenario.name(),
            );
        }
        let mut walls: Vec<_> = case_reports.iter().map(|report| report.wall).collect();
        let mut acquisitions: Vec<_> = case_reports
            .iter()
            .map(|report| report.acquisition)
            .collect();
        let mut microb_gens: Vec<_> = case_reports
            .iter()
            .map(|report| report.microb_gen)
            .collect();
        let mut microb_evals: Vec<_> = case_reports
            .iter()
            .map(|report| report.microb_eval)
            .collect();
        let (wall_median, wall_min, wall_max) = summarize(&mut walls);
        let (acq_median, acq_min, acq_max) = summarize(&mut acquisitions);
        let (gen_median, _, _) = summarize(&mut microb_gens);
        let (eval_median, _, _) = summarize(&mut microb_evals);
        let archive_label = if first.startup_established == 0 {
            "startup-empty -> populated"
        } else if first.startup_candidates > 500 {
            "planted-populated"
        } else {
            "constructor-populated"
        };
        eprintln!(
            "Acquisition route probe [{}] SUMMARY: wall median={wall_median:?} ({wall_min:?}..{wall_max:?}) acquisition median={acq_median:?} ({acq_min:?}..{acq_max:?}) microb_gen median={gen_median:?} microb_eval median={eval_median:?} route native_full_applies={} archive={archive_label} established:{}->{} candidates:{}->{} events={}/{} hits={}/{} incorp={}/{}",
            scenario.name(),
            first.native_full_applies,
            first.startup_established,
            first.post_established,
            first.startup_candidates,
            first.post_candidates,
            first.microbiome_events,
            first.infection_events,
            first.hits_carriage,
            first.hits_infection,
            first.incorp_carriage,
            first.incorp_infection,
        );
    }
}
