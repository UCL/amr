use super::*;

#[test]
fn syndrome_projection_is_active_symptomatic_and_unique() {
    // The official `collect_active_symptomatic_syndromes` includes each
    // syndrome once when a record is strictly above INFECTION_EPS and
    // has a latched symptom. Follow the record from production onset
    // through clearing or retirement to check when treatment can see it.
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
    let symptom_threshold = crate::config::PARAMETERS
        .get(&format!(
            "{}_symptom_onset_threshold_level",
            BACTERIA_LIST[bacteria]
        ))
        .copied()
        .expect("the selected bacterium must define a symptom threshold");
    let symptom_level = f64::from_bits(symptom_threshold.to_bits() + 1);
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let syndrome = shard.infections[bacteria].syndrome[journey.record] as usize;
    assert!(
        shard.active_syndromes_for_person(person).is_empty(),
        "a stripped lingering record contributes no syndrome context"
    );
    // Rebound with clinical progression disabled, then latch the symptom
    // through the separately pinned production draw:
    // splitmix64 key at (seed 0x469, day 25552-person0-bacteria0-t25553)
    // has unit 9.7e-4, so any onset probability >= 0.001 fires.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    let clinical_progression = shard.clinical_progression;
    assert!(
        clinical_progression,
        "the control must restore the production onset route after rebound"
    );
    shard.clinical_progression = false;
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    assert_eq!(
        shard.infections[bacteria].clinical_flags[journey.record] & INFECTION_CLINICAL_SYMPTOMATIC,
        0,
        "the rebound step must not contaminate the separately pinned onset"
    );
    shard.clinical_progression = clinical_progression;
    shard.infections[bacteria].clearance_duration_days[journey.record] = 200;
    shard.infections[bacteria].baseline_change[journey.record] =
        symptom_level - shard.infections[bacteria].level[journey.record];
    let onset_probability =
        shard
            .clinical_program
            .symptom_onset_probability(bacteria, symptom_level, 200);
    assert!(
        onset_probability >= 0.001,
        "the pinned onset draw needs probability >= 0.001, got {onset_probability}"
    );
    shard.progress_infections(25_553, 0x469);
    assert!(
        shard.infections[bacteria].level[journey.record] >= symptom_threshold,
        "the real onset step must reach the configured symptom threshold"
    );
    assert_eq!(
        shard.infections[bacteria].clinical_flags[journey.record] & INFECTION_CLINICAL_SYMPTOMATIC,
        INFECTION_CLINICAL_SYMPTOMATIC,
        "the pinned production onset latches"
    );
    assert!(
        shard.active_syndromes_for_person(person).is_only(syndrome),
        "the projection appears after the pinned production onset"
    );
    // A second active record with the SAME syndrome still yields one
    // unique treatment-syndrome entry.
    let other = 1usize;
    let other_record = push_route_test_infection(&mut shard, &program, person, other, 0, 0);
    shard
        .acquisition_population
        .set_infected(other, person, true);
    let other_context_class = classify_infection_context(
        &shard.infections[other],
        other_record,
        shard.care_population.is_hospitalized(person),
    );
    adjust_infection_context_stocks(
        &shard.daily_summary_exchange,
        shard.worker_id,
        other,
        other_context_class,
        true,
    );
    shard.infections[other].syndrome[other_record] = syndrome as u8;
    shard.infections[other].clinical_flags[other_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[other] += 1;
    let unique = shard.active_syndromes_for_person(person);
    assert!(
        unique.is_only(syndrome),
        "two active symptomatic infections with the same syndrome behave as one"
    );
    let context = shard.treatment_selection_context(person, 25_554);
    assert!(
        context.active_syndromes.is_only(syndrome),
        "the treatment selection context is fed the unique set"
    );
    // Down-cross the first record: its clinical state is stripped; the
    // second record remains visible in the on-demand projection.
    {
        let infection = &mut shard.infections[bacteria];
        infection.antibiotic_effect[journey.record] = 0.0;
        infection.response_multiplier[journey.record] = 1.0;
        infection.baseline_change[journey.record] =
            LINGERING_LEVEL - infection.level[journey.record];
    }
    shard.progress_infections(25_555, 0xD1A6_0019);
    assert!(
        (0.0001..=INFECTION_EPS).contains(&shard.infections[bacteria].level[journey.record]),
        "the production down-cross must return the first record to the retained band"
    );
    shard.infections[bacteria].baseline_change[journey.record] = 0.0;
    assert!(
        shard.active_syndromes_for_person(person).is_only(syndrome),
        "the second active symptomatic record remains visible"
    );
    // Retire the second record through production clearance: no visible
    // record remains.
    shard.steady_state_clearance_replacement = false;
    shard.infections[other].baseline_change[other_record] = -1.0;
    shard.progress_infections(25_556, 0xD1A6_0008);
    assert!(
        shard.active_syndromes_for_person(person).is_empty(),
        "retirement removes the remaining visible record"
    );
    // Rebound the first record with progression disabled: nothing is
    // resurrected. It becomes visible again only through a separately
    // pinned production onset.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_557);
    shard.clinical_progression = false;
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_558);
    assert!(
        shard.active_syndromes_for_person(person).is_empty(),
        "rebound does not resurrect the stripped contribution"
    );
    assert_eq!(
        shard.infections[bacteria].clinical_flags[journey.record] & INFECTION_CLINICAL_SYMPTOMATIC,
        0,
        "the repeat rebound must not contaminate the separately pinned onset"
    );
    shard.clinical_progression = clinical_progression;
    shard.infections[bacteria].clearance_duration_days[journey.record] = 200;
    shard.infections[bacteria].baseline_change[journey.record] =
        symptom_level - shard.infections[bacteria].level[journey.record];
    // Preserve the original pinned draw at a later monotonic day by
    // cancelling the changed timestep term in the counter key.
    let repeat_seed = 0x469u64
        ^ 25_553u64.wrapping_mul(0xDB4F_0B91_75AE_2165)
        ^ 25_559u64.wrapping_mul(0xDB4F_0B91_75AE_2165);
    shard.progress_infections(25_559, repeat_seed);
    assert!(
        shard.active_syndromes_for_person(person).is_only(syndrome),
        "the projection becomes visible again through one real onset"
    );
}

#[test]
fn syndrome_zero_is_invisible_to_treatment_even_if_test_state_is_symptomatic() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = 0usize;
    let person = 0usize;
    let record = push_route_test_infection(&mut shard, &program, person, bacteria, 0, 0);
    assert_eq!(shard.infections[bacteria].syndrome[record], 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;

    assert_ne!(
        shard.symptomatic_infections_by_person[person], 0,
        "the control must contain a raw symptomatic flag"
    );
    let initiation = shard.treatment_initiation_context(person);
    let selection = shard.treatment_selection_context(person, 25_550);
    assert!(
        !initiation.symptomatic_infection_present
            && !selection.symptomatic_infection_present
            && selection.active_syndromes.is_empty(),
        "official treatment visibility derives from valid syndromes 1..=10, not the raw flag"
    );
}

#[test]
fn uti_local_gate_uses_the_integrated_visible_syndrome_projection() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let nitrofurantoin = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "nitrofurantoin")
        .unwrap();
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let mark_symptomatic = |shard: &mut GenotypeShard, bacteria: usize, record: usize| {
        shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
        increment_person_count(
            &mut shard.symptomatic_infections_by_person[0],
            &mut shard.symptomatic_people,
        );
        shard.symptomatic_records_by_bacteria[bacteria] += 1;
    };
    let first_uti = push_route_test_infection_with_syndrome(&mut shard, &program, 0, 0, 0, 1, 0);
    mark_symptomatic(&mut shard, 0, first_uti);
    let duplicate_uti =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, 1, 0, 1, 0);
    mark_symptomatic(&mut shard, 1, duplicate_uti);
    let non_uti = push_route_test_infection_with_syndrome(&mut shard, &program, 0, 2, 0, 2, 0);

    let selected = |shard: &GenotypeShard| {
        let context = shard.treatment_selection_context(0, u32::MAX as u64);
        let mut scores = Vec::new();
        let mut weights = Vec::new();
        shard
            .treatment_program
            .choose_drug(
                &program,
                context,
                u32::MAX as u64,
                bl08ab_drug_bit(nitrofurantoin),
                0,
                0x0823_0000_0000_0002,
                &mut scores,
                &mut weights,
                |_bacteria, _drug| 0.0,
            )
            .is_some()
    };

    assert!(shard.active_syndromes_for_person(0).is_only(1));
    assert!(
        selected(&shard),
        "duplicate visible UTI records collapse to the eligible singleton set"
    );

    assert!(shard.infections[2].clinical_flags[non_uti] & INFECTION_CLINICAL_SYMPTOMATIC == 0);
    assert!(shard.active_syndromes_for_person(0).is_only(1));
    assert!(
        selected(&shard),
        "an asymptomatic non-UTI record stays outside selection information"
    );

    mark_symptomatic(&mut shard, 2, non_uti);
    shard.infections[2].level[non_uti] = INFECTION_EPS;
    assert!(shard.active_syndromes_for_person(0).is_only(1));
    assert!(
        selected(&shard),
        "an exactly-at-threshold non-UTI record is not visible"
    );

    shard.infections[2].level[non_uti] = eps_successor;
    for syndrome in 2..=10u8 {
        shard.infections[2].syndrome[non_uti] = syndrome;
        let projected = shard.active_syndromes_for_person(0);
        assert!(projected.contains(1) && projected.contains(syndrome as usize));
        assert!(
            !selected(&shard),
            "visible UTI plus syndrome {syndrome} must block the local-UTI drug"
        );
    }
}

#[test]
fn treatment_selection_ast_ready_requires_every_identified_result() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let person = 0usize;
    let first_bacteria = 0usize;
    let second_bacteria = 1usize;
    let first_record =
        push_route_test_infection(&mut shard, &program, person, first_bacteria, 0, 0);
    let second_record =
        push_route_test_infection(&mut shard, &program, person, second_bacteria, 0, 0);
    let first_slot = shard.diagnostics.allocate();
    let second_slot = shard.diagnostics.allocate();
    shard.diagnostics.initiate(first_slot, 25_550);
    shard.diagnostics.initiate(second_slot, 25_550);
    shard.infections[first_bacteria].diagnostic_slot[first_record] = first_slot;
    shard.infections[second_bacteria].diagnostic_slot[second_record] = second_slot;

    let pending = shard.treatment_selection_context(person, 25_550);
    assert_eq!(pending.identified_bacteria_mask.count_ones(), 2);
    assert_eq!(
        pending.regional_surveillance_bacteria_mask,
        pending.identified_bacteria_mask
    );
    assert!(!pending.identified_ast_results_ready);

    let first_profile = shard.infections[first_bacteria].profile[first_record];
    shard
        .infection_genotypes
        .retain_profile(first_bacteria, first_profile);
    shard.diagnostics.set_result(first_slot, first_profile, 0);
    assert!(
        !shard
            .treatment_selection_context(person, 25_550)
            .identified_ast_results_ready,
        "one pending identified panel keeps the aggregate readiness false"
    );

    let second_profile = shard.infections[second_bacteria].profile[second_record];
    shard
        .infection_genotypes
        .retain_profile(second_bacteria, second_profile);
    shard.diagnostics.set_result(second_slot, second_profile, 0);
    assert!(
        shard
            .treatment_selection_context(person, 25_550)
            .identified_ast_results_ready,
        "all identified panels ready makes regional surveillance unnecessary"
    );
}

#[test]
fn empiric_treatment_surveillance_uses_syndrome_plausible_bacteria() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let person = 0usize;
    let hidden_ecoli = route_test_bacteria_idx("escherichia_coli");
    let gonorrhoea = route_test_bacteria_idx("neisseria_gonorrhoeae");
    let chlamydia = route_test_bacteria_idx("chlamydia_trachomatis");
    let record = push_route_test_infection(&mut shard, &program, person, hidden_ecoli, 0, 0);
    shard.infections[hidden_ecoli].syndrome[record] = 8;
    shard.infections[hidden_ecoli].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;

    let context = shard.treatment_selection_context(person, 25_550);
    assert_eq!(context.identified_bacteria_mask, 0);
    assert!(context.active_syndromes.is_only(8));
    assert_eq!(
        context.regional_surveillance_bacteria_mask & (1u64 << hidden_ecoli),
        0,
        "empiric surveillance must not use the hidden infecting bacterium"
    );
    assert_ne!(
        context.regional_surveillance_bacteria_mask & (1u64 << gonorrhoea),
        0
    );
    assert_ne!(
        context.regional_surveillance_bacteria_mask & (1u64 << chlamydia),
        0
    );
}

#[test]
fn treatment_syndrome_projection_uses_bacteria_order_not_owner_link_order() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let person = 0usize;
    let successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    for (bacteria, syndrome) in [(0usize, 4u8), (1, 9), (2, 2)] {
        let record = push_route_test_infection(&mut shard, &program, person, bacteria, 0, 0);
        shard.infections[bacteria].level[record] = successor;
        shard.infections[bacteria].syndrome[record] = syndrome;
        shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    }
    assert_eq!(
        shard
            .person_infections
            .records_for_person(person)
            .map(|reference| reference.bacteria as usize)
            .collect::<Vec<_>>(),
        vec![2, 1, 0],
        "the control must traverse the owner links in LIFO order"
    );

    let projected = shard.active_syndromes_for_person(person);
    assert_eq!(
        projected.ordered().collect::<Vec<_>>(),
        vec![4, 9, 2],
        "the official projection follows first BACTERIA_LIST occurrence"
    );
    let selection = shard.treatment_selection_context(person, 25_550);
    assert_eq!(
        selection.active_syndromes.ordered().collect::<Vec<_>>(),
        vec![4, 9, 2],
        "selection must retain the authoritative bacteria order"
    );
}

#[test]
fn treatment_syndrome_projection_deduplicates_all_bacteria_without_overflow() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let person = 0usize;
    let successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    for bacteria in 0..program.bacteria_count() {
        let record = push_route_test_infection(&mut shard, &program, person, bacteria, 0, 0);
        shard.infections[bacteria].level[record] = successor;
        shard.infections[bacteria].syndrome[record] = 4;
        shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    }
    assert_eq!(
        program.bacteria_count(),
        BACTERIA_LIST.len(),
        "the guard must cover every modelled bacterium"
    );
    let projected = shard.active_syndromes_for_person(person);
    assert!(projected.is_only(4));
    assert_eq!(projected.ordered().collect::<Vec<_>>(), vec![4]);
    assert!(
        shard
            .treatment_selection_context(person, 25_550)
            .active_syndromes
            .is_only(4),
        "the production selection scan must remain unique at the full model bound"
    );
}

#[test]
fn cessation_requires_a_positive_episode_infection() {
    // Current-upstream episode ownership (`UCL/amr` 2e75f430): a
    // recognized potent infection is relevant for cessation at every
    // positive level — the sub-0.0001 carve-out no longer exists, so a
    // fading record down to the smallest positive double still drives
    // the infection-specific route. Only an absent record yields None.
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
    let lower_successor = f64::from_bits(0.0001f64.to_bits() + 1);
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let drug = (0..program.drug_count())
        .max_by(|&a, &b| {
            program.pair_potency()[program.pair_index(bacteria, a)]
                .total_cmp(&program.pair_potency()[program.pair_index(bacteria, b)])
        })
        .expect("at least one drug");
    assert!(
        program.pair_potency()[program.pair_index(bacteria, drug)] > 0.0,
        "the guard needs a potent pair"
    );
    assert!(
        shard
            .treatment_program
            .bacteria_recognized(bacteria, 25_552),
        "the guard needs a recognized bacterium"
    );
    let _ = shard.treatments.start(person, drug, 25_551, 1.0);
    shard.treatments.rebuild_activity_snapshot();
    park_at_exact_level(&mut shard, &journey, 0.0001, 25_551);
    assert_eq!(
        shard.primary_cessation_infection(person, drug, 25_552),
        Some((bacteria, journey.record)),
        "exact 0.0001 is a relevant cessation infection under episode ownership"
    );
    step_to_exact_level(&mut shard, &journey, lower_successor, 25_552);
    assert_eq!(
        shard.primary_cessation_infection(person, drug, 25_552),
        Some((bacteria, journey.record)),
        "the successor is the infection-specific cessation driver"
    );
    // Below the old 0.0001 carve-out, still positive: the fading record
    // remains the same episode and keeps driving cessation. Arrange the
    // bits directly (the parking helper only covers the band). Drive the
    // ladder all the way down to `f64::MIN_POSITIVE`, the smallest
    // positive level the ownership law still counts.
    for still_positive in [f64::from_bits(0.0001f64.to_bits() - 1), f64::MIN_POSITIVE] {
        shard.infections[bacteria].level[journey.record] = still_positive;
        shard.infections[bacteria].baseline_change[journey.record] = 0.0;
        shard.infections[bacteria].antibiotic_effect[journey.record] = 0.0;
        shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
        shard.progress_infections(25_553, 0xD1A6_0008);
        assert_eq!(
            shard.infections[bacteria].level[journey.record].to_bits(),
            still_positive.to_bits(),
            "level {still_positive}: the zero-growth step preserves the arranged bits"
        );
        assert_eq!(
            shard.primary_cessation_infection(person, drug, 25_553),
            Some((bacteria, journey.record)),
            "level {still_positive}: every positive level is a relevant cessation infection"
        );
    }
    // Negative controls on the same single owner (no duplicate pair is
    // constructed): an exact-zero level — the retirement boundary — and
    // a genuinely absent record both yield no relevant infection.
    shard.infections[bacteria].level[journey.record] = 0.0;
    assert_eq!(
        shard.primary_cessation_infection(person, drug, 25_553),
        None,
        "an exact-zero level is not a relevant cessation infection"
    );
    shard.steady_state_clearance_replacement = false;
    shard.progress_infections(25_554, 0xD1A6_000B);
    assert!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .is_none(),
        "the zero-level record retires through the production pop loop"
    );
    assert_eq!(
        shard.primary_cessation_infection(person, drug, 25_554),
        None,
        "an absent record is not a relevant cessation infection"
    );
}

#[test]
fn lingering_contract_band_records_carry_no_sepsis_or_mortality_exposure() {
    // Check three boundaries in the lingering band. EPS gates sepsis
    // onset, the v1 recovery rule clears a stale sepsis flag, and the
    // non-sepsis infection mortality threshold lies well above the band.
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
    // Onset: the band record draws no onset evaluation at all.
    let (evaluations, onsets, _) = shard.progress_sepsis_onset(25_551, 0x5E95_0001);
    assert_eq!(evaluations, 0, "no onset evaluation below INFECTION_EPS");
    assert_eq!(onsets, 0);
    // Mortality: the non-sepsis route is level-gated (0.5), so the band
    // record contributes zero exposure.
    assert_eq!(
        shard.mortality_program.infection_non_sepsis_probability(
            bacteria,
            shard.infections[bacteria].syndrome[journey.record] as usize,
            shard.infections[bacteria].level[journey.record],
            shard.age_days_at_anchor_by_person[person].max(0) as u32,
            false,
            false,
        ),
        0.0,
        "the band record has zero non-sepsis mortality exposure"
    );
    // Isolate the outer EPS mortality gate from the default parameters.
    // Lower the non-sepsis minimum below the band so the mirror
    // probability is positive, and set a stale sepsis flag. Observation
    // must still record zero sepsis and zero non-sepsis exposure.
    let mut mortality_program = MortalityProgram::from_default_store();
    mortality_program.set_infection_minimum_level_for_test(0.0);
    shard.mortality_program = Arc::new(mortality_program);
    let positive_mirror = shard.mortality_program.infection_non_sepsis_probability(
        bacteria,
        shard.infections[bacteria].syndrome[journey.record] as usize,
        shard.infections[bacteria].level[journey.record],
        shard.age_days_at_anchor_by_person[person].max(0) as u32,
        false,
        false,
    );
    assert!(
        positive_mirror > 0.0,
        "with the minimum lowered, the band record's mirror probability is positive"
    );
    shard.infections[bacteria].clinical_flags[journey.record] |= INFECTION_CLINICAL_SEPSIS;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[person],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
    shard.progress_sepsis_onset(25_552, 0x5E95_0002);
    assert!(
        shard.acute_mortality.touched_people().is_empty(),
        "a stale flagged band record produces zero mortality touches"
    );
    assert!(!shard.acute_mortality.has_sepsis(person));
    assert_eq!(shard.acute_mortality.infection_non_sepsis_risk(person), 0.0);
    // A stale flagged band state (e.g. seeded): the v1-consistent
    // recovery clear removes it exactly once.
    shard.progress_sepsis_recovery(25_553, 0x5E95_0003);
    assert_eq!(
        shard.infections[bacteria].clinical_flags[journey.record] & INFECTION_CLINICAL_SEPSIS,
        0,
        "the stale lingering sepsis flag is cleared"
    );
    assert_eq!(shard.sepsis_infections_by_person[person], 0);
    assert_eq!(shard.sepsis_people, 0);
    assert_eq!(shard.sepsis_records_by_bacteria[bacteria], 0);
}

fn sepsis_alignment_fixture() -> (GenotypeShard, Arc<V3ScientificProgram>, usize, usize) {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    mark_route_test_infection_septic(&mut shard, 0, bacteria, record);
    shard.infections[bacteria].baseline_change[record] =
        INFECTION_EPS * 0.5 - shard.infections[bacteria].level[record];
    shard.infections[bacteria].antibiotic_effect[record] = 0.0;
    shard.infections[bacteria].response_multiplier[record] = 1.0;
    shard.immune_clearance = false;
    shard.steady_state_clearance_replacement = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();
    (shard, program, bacteria, record)
}

#[test]
fn septic_down_cross_keeps_sepsis_until_next_onset_stage() {
    const DAY: u64 = 33_580;
    let (mut shard, _program, bacteria, record) = sepsis_alignment_fixture();
    // A test-only saturated admission law makes the actual care-group
    // update observable: non-septic probability zero, septic one.
    let mut map = crate::config::PARAMETERS.clone();
    map.insert("hospitalization_base_log_odds".to_owned(), -1000.0);
    map.insert("hospitalization_log_odds_sepsis".to_owned(), 2000.0);
    map.insert(
        "hospitalization_prevent_discharge_with_sepsis".to_owned(),
        1.0,
    );
    let store = crate::config::parameter_store_from_map_for_test(&map);
    shard.care_program = Arc::new(CareProgram::from_store(&store));
    let mut episodes = ClinicalEpisodeOutputTracker::default();
    episodes.start_sepsis(
        DAY as u32,
        true,
        0,
        bacteria,
        DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
        false,
    );
    shard.clinical_episode_outputs = Some(episodes);
    shard.daily_summary.begin_day(true);
    shard.progress_infections(DAY, 0x5E95_C105);
    assert!(shard.infections[bacteria].level[record] > 0.0);
    assert!(shard.infections[bacteria].level[record] <= INFECTION_EPS);
    assert_ne!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CLINICAL_SEPSIS,
        0
    );
    assert_eq!(
        (
            shard.sepsis_infections_by_person[0],
            shard.sepsis_people,
            shard.sepsis_records_by_bacteria[bacteria]
        ),
        (1, 1, 1)
    );
    assert_eq!(shard.pending_lingering_sepsis_clears, vec![(0, bacteria)]);
    shard.assert_clinical_aggregates();
    shard.finish_daily_summary(DAY);
    let log = publish_daily_summary(&mut shard, DAY);
    let row = log.row(0).unwrap();
    assert_eq!(row.scalar(DailyScalar::NumberWithSepsis), 1);
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::SepsisInfections)[bacteria],
        1
    );
    shard.reconcile_recovered_clinical_episodes();
    shard.synchronize_care_contexts(DAY, 0xCA2E);
    assert!(!shard
        .care_program
        .discharge_allowed(0, shard.sepsis_infections_by_person[0], 0));
    shard.progress_hospitalization(DAY + 1, 0xCA2E);
    assert!(
        shard.care_population.is_hospitalized(0),
        "next hospital stage observes the retained septic admission group"
    );
    assert!(!shard
        .care_program
        .discharge_allowed(0, shard.sepsis_infections_by_person[0], 0));
    let pending = shard.pending_lingering_sepsis_clears.clone();
    let with_pending = shard.schema6_model_state_digest();
    shard.pending_lingering_sepsis_clears.clear();
    assert_ne!(
        with_pending,
        shard.schema6_model_state_digest(),
        "future-state witness includes sparse pending work"
    );
    shard.pending_lingering_sepsis_clears = pending;
    let (evaluations, onsets, _) = shard.progress_sepsis_onset(DAY + 1, 0x5E95);
    assert_eq!((evaluations, onsets), (0, 0));
    assert!(!shard.acute_mortality.has_sepsis(0));
    assert_eq!(shard.progress_sepsis_recovery(DAY + 1, 0x5E95).0, 0);
    assert_eq!(
        (
            shard.sepsis_infections_by_person[0],
            shard.sepsis_people,
            shard.sepsis_records_by_bacteria[bacteria]
        ),
        (0, 0, 0)
    );
    assert!(shard.pending_lingering_sepsis_clears.is_empty());
    shard.assert_clinical_aggregates();
    // Inject a stored output-activity mask to exercise observer/closure
    // plumbing on the extra open day. Ordinary activity calculation
    // leaves a record that starts this stage lingering with a zero mask.
    route_test_start_drug(&mut shard, 0, 0);
    shard.infections[bacteria].enable_output_activity_tracking();
    shard.infections[bacteria]
        .output_effective_drug_mask
        .as_mut()
        .unwrap()[record] = 1;
    shard.observe_clinical_effective_therapy(DAY + 1);
    shard.reconcile_recovered_clinical_episodes();
    shard
        .clinical_episode_outputs
        .as_mut()
        .unwrap()
        .start_sepsis(
            (DAY + 2) as u32,
            true,
            0,
            bacteria,
            DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
            false,
        );
    let output = shard
        .clinical_episode_outputs
        .take()
        .unwrap()
        .finish_horizon();
    let count = |field| {
        output
            .patches
            .iter()
            .filter(|p| p.field == field)
            .map(|p| p.count)
            .sum::<u64>()
    };
    assert_eq!(
        count(DailyClinicalEpisodeCount::SepsisEffectiveOneDay),
        1,
        "episode must remain open on crossing day"
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic),
        2,
        "episode must close at the next end-of-day reconciliation"
    );
    shard.infections[bacteria].baseline_change[record] =
        INFECTION_EPS * 2.0 - shard.infections[bacteria].level[record];
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(DAY + 1, 0x5E95_C106);
    assert_eq!(
        shard.infections[bacteria].clinical_flags[record] & INFECTION_CLINICAL_SEPSIS,
        0,
        "rebound alone cannot resurrect sepsis"
    );
    let mut map = crate::config::PARAMETERS.clone();
    map.insert(
        "escherichia_coli_sepsis_baseline_log_odds".to_owned(),
        1000.0,
    );
    let store = crate::config::parameter_store_from_map_for_test(&map);
    shard.clinical_program = Arc::new(ClinicalProgressionProgram::from_store(&store));
    shard.clinical_progression = true;
    assert_eq!(
        shard.progress_sepsis_onset(DAY + 2, 0x5E95).1,
        1,
        "ordinary onset can re-establish sepsis after rebound"
    );
}

#[test]
fn septic_fading_testing_context_is_visible_in_both_bacterium_orders() {
    const DAY: u64 = 33_580;
    for septic_first in [true, false] {
        for ast in [false, true] {
            let (mut shard, program) = route_test_shard(1);
            reset_route_test_state(
                &mut shard,
                1,
                program.bacteria_count(),
                program.mechanism_count(),
            );
            reset_route_test_care(&mut shard, 1);
            let first = route_test_bacteria_idx("escherichia_coli");
            let second = route_test_bacteria_idx("klebsiella_pneumoniae");
            assert!(first < second);
            let (a, b) = if septic_first {
                (first, second)
            } else {
                (second, first)
            };
            let ar = push_route_test_infection(&mut shard, &program, 0, a, 0, 0);
            let br = push_route_test_infection(&mut shard, &program, 0, b, 0, 0);
            mark_route_test_infection_septic(&mut shard, 0, a, ar);
            shard.infections[a].baseline_change[ar] =
                INFECTION_EPS * 0.5 - shard.infections[a].level[ar];
            shard.infections[b].baseline_change[br] = 0.0;
            shard.infections[b].clearance_duration_days[br] = 10;
            shard.infections[b].clinical_flags[br] |= INFECTION_CLINICAL_SYMPTOMATIC;
            increment_person_count(
                &mut shard.symptomatic_infections_by_person[0],
                &mut shard.symptomatic_people,
            );
            shard.symptomatic_records_by_bacteria[b] += 1;
            if ast {
                under_care_identify(&mut shard, b, br);
            }
            shard.immune_clearance = false;
            shard.steady_state_clearance_replacement = false;
            shard.clinical_progression = false;
            shard.seed_infection_context_stocks();
            shard.daily_summary.begin_day(true);
            let rates = shard.testing_program.daily_rates(DAY);
            let context = testing_context(
                shard.acquisition_population.context(0),
                shard.immunodeficient_by_person[0] != 0,
                true,
            );
            let mut no_sepsis = context;
            no_sepsis.has_sepsis = false;
            let expected = if ast {
                shard.testing_program.resistance_probability(rates, context)
            } else {
                shard.testing_program.bacterial_probability(rates, context)
            };
            let without = if ast {
                shard
                    .testing_program
                    .resistance_probability(rates, no_sepsis)
            } else {
                shard
                    .testing_program
                    .bacterial_probability(rates, no_sepsis)
            };
            assert!(
                expected > without && without > 0.0,
                "testing multiplier witness must be non-vacuous"
            );
            shard.progress_infections(DAY, 0x5E95_7E57);
            let observed = shard
                .sepsis_testing_observations
                .iter()
                .find(|e| e.2 == b && e.3 == ast)
                .expect("actual testing decision must execute");
            assert!(observed.4);
            assert_eq!(observed.5.to_bits(), expected.to_bits());
            assert_eq!(shard.sepsis_fading_crossings.len(), 1);
        }
    }
}

#[test]
fn pending_sepsis_clear_handles_retirement_death_and_defensive_stale_keys() {
    const DAY: u64 = 33_580;
    for immune in [false, true] {
        let (mut shard, _program, bacteria, record) = sepsis_alignment_fixture();
        if immune {
            shard.immune_clearance = true;
            shard.infections[bacteria].clearance_base_log_odds[record] = f64::INFINITY;
            shard.infections[bacteria].baseline_change[record] = 0.0;
        } else {
            shard.infections[bacteria].baseline_change[record] = -2.0;
        }
        shard.progress_infections(DAY, 0x5E95_C1EA);
        assert!(shard.person_infections.find_bacteria(0, bacteria).is_none());
        assert_eq!(shard.sepsis_people, 0);
        assert!(shard.pending_lingering_sepsis_clears.is_empty());
    }
    for stale in 0..3 {
        let (mut shard, _program, bacteria, record) = sepsis_alignment_fixture();
        shard.progress_infections(DAY, 0x5E95_C105);
        assert_eq!(shard.pending_lingering_sepsis_clears.len(), 1);
        // Deliberate defensive stage arrangements, not valid end-of-run
        // checkpoints. Drain before invoking the strict invariant.
        match stale {
            0 => shard.kill_person(0, DAY, DEATH_CAUSE_BACKGROUND),
            1 => {
                assert_eq!(shard.progress_sepsis_recovery(DAY, 0x5E95).0, 0);
            }
            _ => {
                shard.infections[bacteria].baseline_change[record] =
                    INFECTION_EPS * 2.0 - shard.infections[bacteria].level[record];
                shard.progress_infections(DAY, 0x5E95_C106);
            }
        }
        shard.progress_sepsis_onset(DAY + 1, 0x5E95);
        assert!(shard.pending_lingering_sepsis_clears.is_empty());
        assert_eq!(shard.sepsis_people, usize::from(stale == 2));
    }
}

#[test]
fn pending_sepsis_drains_before_a_different_bacterium_counts_new_person_onset() {
    const DAY: u64 = 33_580;
    let (mut shard, program, a, ar) = sepsis_alignment_fixture();
    let b = route_test_bacteria_idx("klebsiella_pneumoniae");
    let br = push_route_test_infection(&mut shard, &program, 0, b, 0, 0);
    shard.infections[b].baseline_change[br] = 0.0;
    shard.seed_infection_context_stocks();
    shard.progress_infections(DAY, 0x5E95_C105);
    assert!(shard.infections[a].level[ar] <= INFECTION_EPS);
    let mut map = crate::config::PARAMETERS.clone();
    map.insert(
        "klebsiella_pneumoniae_sepsis_baseline_log_odds".to_owned(),
        1000.0,
    );
    let store = crate::config::parameter_store_from_map_for_test(&map);
    shard.clinical_program = Arc::new(ClinicalProgressionProgram::from_store(&store));
    shard.clinical_progression = true;
    shard.daily_summary.begin_day(true);
    assert_eq!(shard.progress_sepsis_onset(DAY + 1, 0x5E95).1, 1);
    assert_eq!(
        shard.daily_summary.counts()[DailyScalar::SepsisEpisodeOnsetPeopleCount as usize],
        1
    );
    assert_eq!(shard.sepsis_infections_by_person[0], 1);
    assert_eq!(shard.sepsis_records_by_bacteria[a], 0);
    assert_eq!(shard.sepsis_records_by_bacteria[b], 1);
}

#[test]
fn non_tail_owner_repair_on_retirement_and_replacement() {
    // When swap_remove moves the last record into an earlier slot,
    // repair both its person-index record number and its slab back-link.
    // Exercise the shared removal transaction through physical retirement
    // and steady-state replacement. Under current upstream episode
    // ownership, reacquisition cannot replace a lingering record. The
    // owned-pair check below covers that separate case.
    let people = 2usize;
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
    // Person 0 holds the TARGET at slab index 0; person 1's MOVED record
    // sits after it at index 1.
    let target = push_route_test_infection(&mut shard, &program, 0, bacteria, 1u64 << 3, 0);
    let moved = push_route_test_infection(&mut shard, &program, 1, bacteria, 1u64 << 7, 0);
    assert_eq!((target, moved), (0, 1));
    shard.acquisition_population.set_infected(bacteria, 0, true);
    shard.acquisition_population.set_infected(bacteria, 1, true);
    shard.seed_infection_context_stocks();
    fn assert_links(shard: &GenotypeShard, bacteria: usize) {
        let infection = &shard.infections[bacteria];
        for record in 0..infection.len() {
            let reference = shard.person_infections.get(infection.person_link[record]);
            assert_eq!(reference.person, infection.person[record]);
            assert_eq!(reference.bacteria as usize, bacteria);
            assert_eq!(reference.record as usize, record);
        }
    }
    // 1. Non-tail PHYSICAL retirement of the target: the moved record
    // slides into slot 0 with both indices repaired.
    shard.steady_state_clearance_replacement = false;
    shard.infections[bacteria].baseline_change[target] = -1.0;
    shard.progress_infections(25_551, 0xD1A6_0009);
    let moved_reference = shard
        .person_infections
        .find_bacteria(1, bacteria)
        .expect("the moved record keeps its owner");
    assert_eq!(
        moved_reference.record as usize, 0,
        "the moved record slides into the retired slot"
    );
    assert_eq!(
        shard.infections[bacteria].person_link[0], moved_reference.link,
        "the slab back-link is repaired with the slide"
    );
    assert_eq!(shard.infections[bacteria].person[0], 1);
    assert_links(&shard, bacteria);
    // 2. Fresh acquisition on the freed pair: person 0 lands at tail
    // through the production apply path, is driven into the fading band,
    // and its owned band pair REJECTS a forced reacquisition — under
    // current-upstream episode ownership no replacement transaction
    // exists, so the slab and every link stay exactly as they were.
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_552);
    assert_eq!(journey.person, 0);
    let target_slot = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("the target's owner")
        .record as usize;
    assert_eq!(target_slot, 1, "the fresh target lands at tail");
    let (_report, _stream) = apply_second_event(&mut shard, &journey, 25_553);
    let retained_reference = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("the owned pair keeps its owner");
    assert_eq!(
        retained_reference.record as usize, 1,
        "a rejected reacquisition never replaces the record"
    );
    assert_eq!(
        shard.infections[bacteria].len(),
        2,
        "the slab keeps both records"
    );
    assert_links(&shard, bacteria);
    // 3. Non-tail retirement of the fading record: person 1's record
    // (slot 0, level parked at 1.0 with zero growth) is faded to exact
    // zero through the production step while person 0's record sits
    // after it, so the canonical retirement swap-removes a non-tail
    // slot and slides person 0's record forward with both indices
    // repaired. Person 0's band record is parked with zero growth so
    // only the non-tail record moves.
    shard.steady_state_clearance_replacement = false;
    shard.infections[bacteria].baseline_change[1] = 0.0;
    shard.infections[bacteria].antibiotic_effect[1] = 0.0;
    shard.infections[bacteria].response_multiplier[1] = 1.0;
    shard.infections[bacteria].baseline_change[0] = 0.0;
    shard.infections[bacteria].antibiotic_effect[0] = 1.0;
    shard.infections[bacteria].response_multiplier[0] = 1.0;
    shard.progress_infections(25_554, 0xD1A6_000A);
    assert_eq!(
        shard.infections[bacteria].len(),
        1,
        "the fading non-tail record retires at exact zero"
    );
    let infection = &shard.infections[bacteria];
    let p0_reference = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("person 0 keeps an owner");
    assert_eq!(
        p0_reference.record as usize, 0,
        "person 0's record slides into slot 0"
    );
    assert_eq!(infection.person_link[0], p0_reference.link);
    assert_links(&shard, bacteria);
}

#[test]
fn hgt_donor_union_distinguishes_band_exclusion_from_carriage_eligibility() {
    // The physical donor index ignores level. The donor predicate applies
    // strict EPS to the infection contribution while allowing carriage.
    // Check both decisions because the index alone cannot show eligibility.
    let people = 1usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    enable_production_donor_index(&mut shard, people, &program);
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
    // An indexed, host-eligible, transferable mechanism for the pair.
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
        .expect("an indexed host-eligible transferable mechanism must exist");
    let plane = shard
        .hgt_donor_index
        .as_ref()
        .and_then(|index| index.plane_of(bacteria, mechanism))
        .expect("the pair must be indexed");
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    let bit = 1u64 << mechanism;
    // Put the mechanism on the lingering infection through the same
    // production transition shape.
    {
        let old_mask = shard.infections[bacteria].any_mask[journey.record];
        let new_mask = old_mask | bit;
        shard.infections[bacteria].any_mask[journey.record] = new_mask;
        if let Some(index) = shard.hgt_donor_index.as_mut() {
            index.transition_infection(person, bacteria, old_mask, new_mask, 0);
        }
    }
    let index = shard.hgt_donor_index.as_ref().expect("donor index");
    assert!(
        index.union_has(plane, person),
        "the union stays level-agnostic"
    );
    assert!(
        index.infection_source_has(plane, person),
        "the infection source membership is level-agnostic"
    );
    assert!(
        !shard.hgt_donor_at_phase_start(person, Some(plane), bacteria, mechanism, bit),
        "the lingering infection contribution is inactive (strict EPS)"
    );
    // Ordinary rebound: the infection contribution becomes eligible
    // again through the exact predicate.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    assert!(
        shard.hgt_donor_at_phase_start(person, Some(plane), bacteria, mechanism, bit),
        "the rebound restores the infection contribution's eligibility"
    );
    // Back into the band, then independent carriage with the mechanism:
    // the union stays valid and carriage is eligible on its own.
    step_to_exact_level(
        &mut shard,
        &journey,
        f64::from_bits(INFECTION_EPS.to_bits() - 1),
        25_553,
    );
    let microbiome_profile = shard
        .microbiome_genotypes
        .activate_mask(&program, bacteria, bit);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        bit,
        microbiome_profile,
        25_553,
        MICROBIOME_EVENT_UNSCHEDULED,
        25_553,
        0xC411_13A6_E001_0000,
        true,
        false,
        None,
    );
    // The infection source no longer carries it (mask change) — the
    // carriage alone must hold the union and the predicate.
    {
        let old_mask = shard.infections[bacteria].any_mask[journey.record];
        let new_mask = old_mask & !bit;
        shard.infections[bacteria].any_mask[journey.record] = new_mask;
        if let Some(index) = shard.hgt_donor_index.as_mut() {
            index.transition_infection(person, bacteria, old_mask, new_mask, bit);
        }
    }
    let index = shard.hgt_donor_index.as_ref().expect("donor index");
    assert!(
        index.union_has(plane, person),
        "the carriage holds the union"
    );
    assert!(
        !index.infection_source_has(plane, person),
        "the infection source dropped the mechanism"
    );
    assert!(
        shard.hgt_donor_at_phase_start(person, Some(plane), bacteria, mechanism, bit),
        "independent carriage remains eligible while the infection lingers"
    );

    // Rejected reacquisition: use three distinct indexed mechanisms so
    // the transaction would be observable if it incorrectly replaced the
    // lingering owner. The old infection-only and independent
    // carriage-only donor planes must remain exact, while the sampled
    // incoming infection-only plane must not be installed.
    let indexed = (0..program.mechanism_count())
        .filter_map(|candidate| {
            shard
                .hgt_donor_index
                .as_ref()
                .and_then(|index| index.plane_of(bacteria, candidate))
                .filter(|_| {
                    program.host_eligible_mechanism_mask(bacteria) & (1u64 << candidate) != 0
                })
                .map(|candidate_plane| (candidate, candidate_plane))
        })
        .take(3)
        .collect::<Vec<_>>();
    assert_eq!(
        indexed.len(),
        3,
        "the carrier-aware replacement guard needs three indexed host-eligible mechanisms"
    );
    let (incoming_mechanism, incoming_plane) = indexed[0];
    let (carriage_mechanism, carriage_plane) = indexed[1];
    let (old_mechanism, old_plane) = indexed[2];
    let incoming_bit = 1u64 << incoming_mechanism;
    let carriage_bit = 1u64 << carriage_mechanism;
    let old_bit = 1u64 << old_mechanism;

    let (old_microbiome_mask, old_microbiome_profile) =
        shard.microbiomes.mask_profile(person, bacteria);
    let carriage_profile = shard.microbiome_genotypes.transition_canonical_mask(
        &program,
        bacteria,
        old_microbiome_profile,
        old_microbiome_mask,
        carriage_bit,
    );
    shard
        .microbiomes
        .set_mask_profile(person, bacteria, carriage_bit, carriage_profile);
    if let Some(index) = shard.hgt_donor_index.as_mut() {
        index.transition_microbiome(person, bacteria, old_microbiome_mask, carriage_bit, true);
    }
    let old_infection_mask = shard.infections[bacteria].any_mask[journey.record];
    let old_profile = shard.infections[bacteria].profile[journey.record];
    let old_bit_profile = shard.infection_genotypes.transition_retained_mask(
        &program,
        bacteria,
        old_profile,
        old_bit,
        true,
    );
    shard.infections[bacteria].profile[journey.record] = old_bit_profile;
    shard.infections[bacteria].any_mask[journey.record] = old_bit;
    shard.infections[bacteria].majority_mask[journey.record] = old_bit;
    if let Some(index) = shard.hgt_donor_index.as_mut() {
        index.transition_infection(person, bacteria, old_infection_mask, old_bit, carriage_bit);
    }

    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xC411_13A6_E001_0001,
        retention_key: 0xC411_13A6_E001_0001,
    };
    // SAFETY: this single test thread uniquely owns worker slot zero
    // for the complete exchange phase.
    unsafe {
        shard.profile_exchange.synchronize_worker(
            0,
            [ProfileObservation {
                region: journey.context.region,
                bacteria: bacteria as u8,
                hospital: journey.context.in_hospital,
                mask: incoming_bit,
            }],
            1.0,
            1.0,
            phase,
        );
    }
    let replacement_stream = 0xbd1e_67e1_d119_5acau64;
    let inheritance_gate = unit_f64(splitmix64(replacement_stream ^ 0xC0AC_29B7_C97C_50DD));
    assert_eq!(
        inheritance_gate.to_bits(),
        0x3fe4_3bff_4436_46ddu64,
        "the pinned stream's carrier-inheritance gate"
    );
    assert!(
        inheritance_gate >= shard.acquisition_program.carrier_inheritance_probability(),
        "the incoming profile must stay independent of carriage"
    );
    let replacement = AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        journey.context,
        replacement_stream,
    );
    let (sampled_any, sampled_majority, _) =
        shard.sample_infection_acquisition_masks(replacement, journey.context, 25_554);
    assert_eq!(sampled_any, incoming_bit);
    assert_eq!(sampled_majority, incoming_bit);
    let owner_before = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the lingering episode owns the pair before reacquisition");
    let record_before =
        named_infection_record_projection(&shard, bacteria, owner_before.record as usize);
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![replacement];
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(25_554, 0xBEE5_0011);
    assert_eq!(
        report.infection.events, 1,
        "the forced event is inspected once"
    );
    assert_eq!(report.infection_prevented, 0);

    let owner_after = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the rejected event retains the lingering owner");
    assert_eq!(owner_after, owner_before);
    assert_eq!(
        named_infection_record_projection(&shard, bacteria, owner_after.record as usize),
        record_before,
        "rejected reacquisition leaves the infection record byte-for-byte unchanged"
    );
    assert_eq!(
        shard.microbiomes.mask(person, bacteria),
        carriage_bit,
        "rejected reacquisition never consumes the carriage compartment"
    );
    let index = shard.hgt_donor_index.as_ref().expect("donor index");
    assert!(!index.infection_source_has(incoming_plane, person));
    assert!(!index.union_has(incoming_plane, person));
    assert!(!index.infection_source_has(carriage_plane, person));
    assert!(index.union_has(carriage_plane, person));
    assert!(index.infection_source_has(old_plane, person));
    assert!(
        index.union_has(old_plane, person),
        "the retained infection-only bit remains in the physical union"
    );
    assert!(
        !shard.hgt_donor_at_phase_start(person, Some(old_plane), bacteria, old_mechanism, old_bit,),
        "the lingering infection source remains ineligible despite physical membership"
    );
    assert!(
        shard.hgt_donor_at_phase_start(
            person,
            Some(carriage_plane),
            bacteria,
            carriage_mechanism,
            carriage_bit,
        ),
        "the independent carriage source remains eligible"
    );
}

#[test]
fn testing_stocks_follow_production_identification_and_strip() {
    // Follow identification, resistance-test initiation and the AST
    // result snapshot through production publication. Check release when
    // the level crosses downward and reclamation of the diagnostic
    // result profile.
    let people = 1usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.collect_testing_summary = true;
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
    let person = journey.person;
    // Active, symptomatic, identification-eligible (mirrored production
    // increments for the arranged symptom state).
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    shard.infections[bacteria].clearance_duration_days[journey.record] = 200;
    shard.infections[bacteria].clinical_flags[journey.record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    // Identification through the pinned production draw: key
    // splitmix64(seed ^ t*C1 ^ person*C2 ^ bacteria*C3 ^ C4) at
    // (0x6f8, 25_553) has unit 7.283e-4, so any identification
    // probability >= 0.001 fires.
    let testing_rates = shard.testing_program.daily_rates(25_553);
    let context = testing_context(shard.acquisition_population.context(person), false, false);
    let identification_probability = shard
        .testing_program
        .bacterial_probability(testing_rates, context);
    assert!(
        identification_probability >= 0.001,
        "the pinned identification draw needs probability >= 0.001, got {identification_probability}"
    );
    shard.progress_infections(25_553, 0x6f8);
    let slot = shard.infections[bacteria].diagnostic_slot[journey.record];
    assert_ne!(slot, NO_DIAGNOSTIC_SLOT, "production identifies the record");
    assert_eq!(shard.identified_infections_by_person[person], 1);
    assert_eq!(shard.diagnostics.active_records(), 1);
    #[cfg(any(test, debug_assertions))]
    assert_eq!(shard.identified_records_by_bacteria[bacteria], 1);
    {
        // The same-day row does not observe the identification; it
        // publishes only from row 25_554 onward.
        let _ = commit_route_test_day(&mut shard, 25_553);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1,
            "a day-t identification is present in row t"
        );
        assert_eq!(
            row.count(DailyTestingField::ResistanceTestedInfections, bacteria),
            0
        );
    }
    // Resistance-test initiation through the pinned production draw
    // (0x331 at 25_554, unit 6.938e-4).
    assert!(
        testing_rates.resistance_available,
        "the guard needs resistance testing available"
    );
    let initiation_probability = shard
        .testing_program
        .resistance_probability(testing_rates, context);
    assert!(
        initiation_probability >= 0.001,
        "the pinned initiation draw needs probability >= 0.001, got {initiation_probability}"
    );
    shard.progress_infections(25_554, 0x331);
    let initiated_day = shard.diagnostics.initiated_day(slot);
    assert_ne!(
        initiated_day, NO_DIAGNOSTIC_DAY,
        "production initiates the AST"
    );
    #[cfg(any(test, debug_assertions))]
    assert_eq!(
        shard.resistance_tested_records_by_bacteria[bacteria], 0,
        "initiation alone must not count as result-ready"
    );
    {
        let _ = commit_route_test_day(&mut shard, 25_554);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1,
            "yesterday's identification is present from row t+1"
        );
        assert_eq!(
            row.count(DailyTestingField::ResistanceTestedInfections, bacteria),
            0,
            "initiation alone never increments the result-ready stock"
        );
    }
    // The result lands when due: a retained snapshot of the record's
    // own active profile.
    let record_profile = shard.infections[bacteria].profile[journey.record];
    let mut due_day = 25_555u64;
    while !shard.testing_program.result_due(initiated_day, due_day) {
        due_day += 1;
        assert!(due_day < 25_600, "the AST result must become due");
    }
    shard.progress_infections(due_day, 0x5EED);
    assert!(
        shard.diagnostics.result_profile(slot).is_valid(),
        "production publishes the AST result snapshot"
    );
    #[cfg(any(test, debug_assertions))]
    assert_eq!(
        shard.resistance_tested_records_by_bacteria[bacteria], 1,
        "completion increments the result-ready record exactly once"
    );
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, record_profile),
        (1, 1),
        "one active record reference plus one retained result snapshot"
    );
    {
        let _ = commit_route_test_day(&mut shard, due_day);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1
        );
        assert_eq!(
            row.count(DailyTestingField::ResistanceTestedInfections, bacteria),
            1,
            "a completed day-t result is present in row t"
        );
    }
    {
        let _ = commit_route_test_day(&mut shard, due_day + 1);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1
        );
        assert_eq!(
            row.count(DailyTestingField::ResistanceTestedInfections, bacteria),
            1,
            "yesterday's result is present from row t+1"
        );
    }
    // Down-cross: the strip releases the slot, the counters, the
    // testing stocks, and the retained snapshot — each exactly once.
    step_to_exact_level(&mut shard, &journey, eps_predecessor, due_day + 1);
    assert_eq!(
        shard.infections[bacteria].diagnostic_slot[journey.record],
        NO_DIAGNOSTIC_SLOT
    );
    assert_eq!(shard.diagnostics.active_records(), 0);
    assert_eq!(shard.identified_infections_by_person[person], 0);
    #[cfg(any(test, debug_assertions))]
    {
        assert_eq!(shard.identified_records_by_bacteria[bacteria], 0);
        assert_eq!(shard.resistance_tested_records_by_bacteria[bacteria], 0);
    }
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, record_profile),
        (0, 1),
        "the snapshot is released; only the lingering slab reference remains"
    );
    {
        let _ = commit_route_test_day(&mut shard, due_day + 2);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            0,
            "the published identified stock is decremented exactly once"
        );
        assert_eq!(
            row.count(DailyTestingField::ResistanceTestedInfections, bacteria),
            0,
            "the published result-ready stock is decremented exactly once"
        );
    }
    // Physical retirement: the last slab reference goes, and the
    // explicit reclaim pass frees the profile.
    shard.steady_state_clearance_replacement = false;
    shard.infections[bacteria].baseline_change[journey.record] = -1.0;
    shard.progress_infections(due_day + 2, 0xD1A6_000B);
    assert_eq!(shard.infections[bacteria].len(), 0);
    assert!(
        shard.infection_genotypes.reclaim_inactive_profiles() >= 1,
        "the fully released profile is reclaimed"
    );
}

#[test]
fn testing_stocks_use_same_day_post_rule_boundary() {
    // The persisted S26 row observes the live stocks before that day's
    // daily rules: an identification made during day t is absent from
    // row t and present only from row t+1.
    let people = 1usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinically_infected_people = 0;
    shard.collect_testing_summary = true;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let bacteria = 0usize;
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    shard.infections[bacteria].clearance_duration_days[journey.record] = 200;
    shard.infections[bacteria].clinical_flags[journey.record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    let testing_rates = shard.testing_program.daily_rates(25_553);
    let context = testing_context(shard.acquisition_population.context(person), false, false);
    let probability = shard
        .testing_program
        .bacterial_probability(testing_rates, context);
    assert!(
        probability >= 0.001,
        "the pinned identification draw needs probability >= 0.001, got {probability}"
    );
    shard.progress_infections(25_553, 0x6f8);
    assert_ne!(
        shard.infections[bacteria].diagnostic_slot[journey.record], NO_DIAGNOSTIC_SLOT,
        "production identifies the record during day t"
    );
    {
        let _ = commit_route_test_day(&mut shard, 25_553);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1,
            "the day-t identification must be present in its persisted row"
        );
    }
    {
        let _ = commit_route_test_day(&mut shard, 25_554);
        let log = shard.daily_summary_exchange.take_testing_log();
        let row = log.row(log.len() - 1).expect("one committed testing row");
        assert_eq!(
            row.count(DailyTestingField::IdentifiedInfections, bacteria),
            1,
            "the day-t identification must be present from row t+1"
        );
    }
}

#[test]
fn active_above_eps_projection_routes_discharge_and_h_pylori_sepsis() {
    // Discharge eligibility and the H. pylori sepsis co-infection rule
    // use the all-bacteria active projection. A physically present record
    // may fall below the threshold. Check the official definition
    // `has_active_infection = any(level > INFECTION_EPS)` and
    // rules:2759-2777.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    // The default H. pylori intercept (-500) is representably positive
    // under the former precise-f64 sigmoid but exactly zero under
    // current-v1's f32 fast-exp surface. Give this gate-focused fixture a
    // finite probability witness so zero means "alone" and positive
    // means the above-EPS co-infection route genuinely opened.
    let mut clinical_map = crate::config::PARAMETERS.clone();
    clinical_map.insert(
        "helicobacter_pylori_sepsis_baseline_log_odds".to_string(),
        -5.0,
    );
    let clinical_store = crate::config::parameter_store_from_map_for_test(&clinical_map);
    shard.clinical_program = Arc::new(ClinicalProgressionProgram::from_store(&clinical_store));
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let bacteria = 0usize;
    assert_ne!(bacteria, h_pylori);
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    // Lingering-only: occupancy says infected, the above-EPS projection
    // says not — and discharge eligibility follows the projection.
    assert_eq!(shard.active_infections_by_person[person], 1);
    assert_eq!(shard.active_above_eps_infections_by_person[person], 0);
    assert!(
        shard.care_program.discharge_allowed(
            shard.active_above_eps_infections_by_person[person],
            shard.sepsis_infections_by_person[person],
            shard.discharge_blocking_drugs_by_person[person],
        ),
        "a hospitalized person with only lingering records is discharge-eligible"
    );
    // Active H. pylori on the same person: the lingering other record
    // must not count as co-infection.
    let hp_record = push_route_test_infection(&mut shard, &program, person, h_pylori, 0, 0);
    assert_eq!(shard.active_above_eps_infections_by_person[person], 1);
    let hp_level = shard.infections[h_pylori].level[hp_record];
    let hp_duration = shard.infections[h_pylori].clearance_duration_days[hp_record];
    let context = SepsisOnsetContext {
        age_days: 10_000,
        region: 0,
        syndrome: 1,
        immunodeficient: false,
        hospitalized: false,
        under_care: false,
        active_infections: shard.active_above_eps_infections_by_person[person],
    };
    assert_eq!(
        shard
            .clinical_program
            .sepsis_onset_probability(h_pylori, hp_level, hp_duration, context),
        0.0,
        "active H. pylori plus only a lingering other remains the alone case"
    );
    // Ordinary rebound: discharge is blocked again and the co-infection
    // route opens — each active projection restored exactly once.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
    assert_eq!(shard.active_above_eps_infections_by_person[person], 2);
    assert!(
        !shard.care_program.discharge_allowed(
            shard.active_above_eps_infections_by_person[person],
            shard.sepsis_infections_by_person[person],
            shard.discharge_blocking_drugs_by_person[person],
        ),
        "the rebound blocks discharge again"
    );
    let context = SepsisOnsetContext {
        active_infections: shard.active_above_eps_infections_by_person[person],
        ..context
    };
    assert!(
        shard
            .clinical_program
            .sepsis_onset_probability(h_pylori, hp_level, hp_duration, context)
            > 0.0,
        "the other's rebound enables the co-infection route"
    );
}

#[test]
fn lingering_contract_owned_pair_rejection_skips_the_prevention_gate() {
    // Current-upstream episode ownership: even a prevention-capable
    // exposure cannot turn a forced event on an owned below-threshold
    // pair into a prevention — the writer's classification recheck
    // rejects the pair before the incoming genotype is ever sampled or
    // evaluated, so no prevention, acquisition, or replacement state
    // moves. Two independent proofs make "gate skipped" causal rather
    // than inferred from a zero count: (1) the pinned preconditions —
    // the identical event samples a susceptible incoming profile whose
    // effective activity exceeds the prevention threshold and whose
    // exact prevention draw passes the configured efficacy; (2) an
    // unowned same-context control pair receiving the identical
    // event/day/exposure prevents exactly once.
    let (mut shard, program) = route_test_shard(64);
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    // Colistin (drug index 57) is a max-potency drug for bacterium 0 at
    // potency 0.9 with configured efficacy 0.7.
    let drug = 57usize;
    let potency = program.pair_potency()[program.pair_index(bacteria, drug)];
    assert_eq!(
        potency, 0.9,
        "the pinned witness needs colistin potency 0.9"
    );
    let _ = shard.treatments.start(journey.person, drug, 0, 1.0);
    let efficacy = shard.program.antibiotic_infection_prevention_efficacy();
    assert_eq!(efficacy, 0.7, "the pinned witness needs efficacy 0.7");
    let day = 25_551u64;
    let event_stream = (0u64..4_096)
        .find(|&stream| unit_f64(infection_prevention_drug_draw(stream, day, drug)) < efficacy)
        .expect("a preventing event-level draw stream");
    let owned_event = AcquisitionEvent::new_for_test(
        journey.person as u32,
        journey.bacteria as u8,
        journey.context,
        event_stream,
    );
    // Proof (1): the pinned preconditions, evaluated through the real
    // production sampler and prevention-activity arithmetic. Had the
    // gate run on this pair, it would have prevented.
    let (any_mask, majority_mask, sampled_from_local_persistence) =
        shard.sample_infection_acquisition_masks(owned_event, journey.context, day);
    let normalized_resistance = shard
        .program
        .canonical_microbiome_resistance(bacteria, drug, any_mask);
    let effective_activity = infection_prevention_activity_from_normalized_resistance(
        potency,
        1.0,
        normalized_resistance,
    );
    assert_eq!(
        (any_mask, majority_mask, sampled_from_local_persistence),
        (0, 0, false),
        "the empty default reservoir yields the literal susceptible incoming profile"
    );
    assert_eq!(
        normalized_resistance.to_bits(),
        0.0f64.to_bits(),
        "literal normalized resistance"
    );
    assert_eq!(
        effective_activity.to_bits(),
        0x3fec_cccc_cccc_cccdu64,
        "literal 0.9 effective-activity witness"
    );
    assert!(
        effective_activity > 0.5,
        "the pinned event must be prevention-capable (susceptible enough): effective_activity={effective_activity} normalized_resistance={normalized_resistance}"
    );
    let draw = infection_prevention_drug_draw(event_stream, day, drug);
    assert!(
        unit_f64(draw) < efficacy,
        "the pinned draw must fall below efficacy"
    );
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![owned_event];
    let pre_any_mask = shard.infections[bacteria].any_mask[journey.record];
    let pre_majority_mask = shard.infections[bacteria].majority_mask[journey.record];
    let pre_profile = shard.infections[bacteria].profile[journey.record];
    let pre_profile_counts = shard
        .infection_genotypes
        .active_and_retained_counts(bacteria, pre_profile);
    let pre_tracker = shard.infection_mechanism_tracker.counts().to_vec();
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(day, 0xBEE5_0000);
    assert_eq!(report.infection.events, 1);
    assert_eq!(
        report.infection_prevented, 0,
        "an owned pair never reaches the prevention gate"
    );
    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1, "no replacement may appear");
    assert_eq!(
        shard
            .person_infections
            .find_bacteria(journey.person, bacteria)
            .map(|reference| reference.record as usize),
        Some(journey.record),
        "one canonical owner, still the retained record"
    );
    assert_eq!(
        infection.stream[journey.record],
        record_stream_of(journey.fresh_stream)
    );
    assert_eq!(infection.level[journey.record], journey.band_level);
    assert_eq!(
        infection.antibiotic_effect[journey.record], STALE_EFFECT_SENTINEL,
        "the rejection leaves the record and its stored numerator untouched"
    );
    assert_eq!(infection.any_mask[journey.record], pre_any_mask);
    assert_eq!(infection.majority_mask[journey.record], pre_majority_mask);
    assert_eq!(infection.profile[journey.record], pre_profile);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, pre_profile),
        pre_profile_counts
    );
    assert_eq!(shard.infection_mechanism_tracker.counts(), pre_tracker);
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria)
            .map(|(scheduled_day, _)| scheduled_day),
        Some(25_550),
        "the rejection publishes no replacement-only state or new schedule"
    );
    assert_eq!(shard.active_infections_by_person[journey.person], 1);
    assert_eq!(
        shard.active_above_eps_infections_by_person[journey.person],
        0
    );
    assert_eq!(
        shard.active_clinical_infections_by_person[journey.person],
        0
    );
    assert!(shard
        .acquisition_population
        .is_infected(bacteria, journey.person));
    shard.daily_summary.finish_distinct_people();
    let incidence_log = publish_daily_summary(&mut shard, 1);
    let incidence_row = incidence_log
        .row(incidence_log.len() - 1)
        .expect("one committed zero-incidence row");
    assert_eq!(incidence_row.scalar(DailyScalar::InfectionsPrevented), 0);
    assert!(
        incidence_row
            .by_bacteria(DailyBacteriaCount::InfectionsPrevented)
            .iter()
            .all(|&count| count == 0),
        "an owned-pair rejection is not a prevention"
    );
    assert_eq!(
        incidence_row.scalar(DailyScalar::InfectionAcquisitionEvents),
        0,
        "a rejected owned pair never commits acquisition incidence"
    );
    assert!(
        incidence_row
            .infection_acquisition_people_by_syndrome()
            .iter()
            .all(|&count| count == 0),
        "a rejected owned pair never enters S82"
    );
    assert_eq!(
        incidence_row.scalar(DailyScalar::NewlyInfectedCount),
        0,
        "a rejected owned pair never commits a distinct newly-infected person"
    );
    assert!(
        incidence_row
            .by_bacteria(DailyBacteriaCount::NewlyInfected)
            .iter()
            .all(|&count| count == 0),
        "a rejected owned pair never commits bacterium-attributed incidence"
    );

    // Proof (2): the unowned same-event control. An otherwise-identical
    // UNOWNED pair — same context (so the sampled incoming profile is
    // identical), same day, same drug, same exposure level, same event
    // stream — receives the identical forced event and demonstrably
    // prevents exactly once. The owned pair's zero prevention count is
    // therefore caused by the ownership rejection, not by a failed
    // gate draw or an unsusceptible profile.
    let (mut control_shard, control_program) = route_test_shard(1);
    reset_route_test_state(
        &mut control_shard,
        1,
        control_program.bacteria_count(),
        control_program.mechanism_count(),
    );
    control_shard.clinically_infected_people = 0;
    control_shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![journey.context],
        vec![0.0],
        control_program.bacteria_count(),
        &control_shard.acquisition_envelopes,
    );
    let control_person = 0usize;
    assert_eq!(
        control_shard.acquisition_population.context(control_person),
        journey.context,
        "the isolated control has the exact owned-event context"
    );
    let _ = control_shard.treatments.start(control_person, drug, 0, 1.0);
    let control_event = AcquisitionEvent::new_for_test(
        control_person as u32,
        journey.bacteria as u8,
        journey.context,
        0x24e0_a7a0_b865_909cu64,
    );
    control_shard.forced_infection_events_for_test = vec![control_event];
    control_shard.daily_summary.begin_day(false);
    control_shard.treatments.rebuild_activity_snapshot();
    let control_report = control_shard.apply_acquisition_events(day, 0xBEE5_0000);
    assert_eq!(control_report.infection.events, 1);
    assert_eq!(
        control_report.infection_prevented, 1,
        "the identical event prevents exactly once on an unowned pair"
    );
    assert_eq!(
        control_shard.infections[bacteria].len(),
        0,
        "the prevented control installs no record"
    );
    assert!(
        control_shard
            .person_infections
            .find_bacteria(control_person, bacteria)
            .is_none(),
        "the prevented control installs no record"
    );
}

#[test]
fn treatment_planes_continue_through_band_and_restart_is_one_shot() {
    // Treatment-episode tracking continues through the positive band
    // under the official `level > 0.0` gate. Assess the restart window
    // once. Both the trigger and the pinned draw must pass. An assessment
    // in the band must preclude another evaluation later.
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
    // Tracking continuity: an armed course keeps accruing days through
    // the band (the official `level > 0.0` gate), with the episode
    // fields preserved.
    let start_level = shard.infections[bacteria].level[journey.record];
    shard.infections[bacteria].mark_treatment_course(journey.record, start_level, 1.0);
    shard.progress_treatment_tracking(25_551, 0x7A11_0002);
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.days_on_treatment[journey.record], 1,
        "the course clock accrues through the band"
    );
    assert_eq!(
        infection.level_at_treatment_start[journey.record], start_level,
        "the treatment-start level is preserved through the band"
    );
    assert_eq!(
        infection.treatment_failure_assessed[journey.record], 0,
        "assessment not yet due"
    );
    // One-shot restart, lost in the band: arm the frontier at an
    // above-trigger cessation state, then let the evaluation day land
    // while the record is lingering.
    let drug = 57usize;
    assert!(
        shard.treatment_program.restart_window_enabled(),
        "the guard needs the restart window enabled"
    );
    assert!(
        shard.treatment_program.restart_window_days() >= 2,
        "the band leg needs at least two days of restart window"
    );
    shard.infections[bacteria].mark_restart_tracking(journey.record, 25_550, drug);
    assert_eq!(
        shard.infections[bacteria].level_at_drug_cessation[journey.record],
        shard.infections[bacteria].level[journey.record]
    );
    shard.progress_treatment_tracking(25_552, 0x7A11_0003);
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.restart_window_assessed[journey.record], 1,
        "the window is evaluated exactly once, even in the band"
    );
    assert!(
        infection.restart_tracking_records.is_empty(),
        "the assessed one-shot frontier is drained"
    );
    // A rebound cannot resurrect the one-shot evaluation.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_553);
    step_to_exact_level(
        &mut shard,
        &journey,
        f64::from_bits(INFECTION_EPS.to_bits() + 1),
        25_554,
    );
    shard.progress_treatment_tracking(25_555, 0x7A11_0004);
    assert_eq!(
        shard.infections[bacteria].restart_window_assessed[journey.record], 1,
        "the assessed flag stays latched after the rebound"
    );

    // Use a fresh, monotonic journey for the successful restart and
    // replacement leg. Reusing the prior journey would run model time
    // backward and would leave the record active at the rejection
    // probe.
    let (mut shard, program) = route_test_shard_tracked_current_state(people);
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
    let drug = 57usize;
    let stream_before_lift = shard.infections[bacteria].stream[journey.record];
    let profile_before_lift = shard.infections[bacteria].profile[journey.record];
    let schedule_before_lift = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);

    // One-shot restart, fired when active at evaluation: lift the level
    // above the 0.1 trigger floor through production, arm the frontier,
    // then let one further production day worsen the infection beyond
    // the configured multiplier. Preserve the pinned return draw at the
    // later monotonic assessment day.
    shard.infections[bacteria].antibiotic_effect[journey.record] = 0.0;
    shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
    shard.infections[bacteria].baseline_change[journey.record] = 0.2;
    shard.progress_infections(25_552, 0xD1A6_000C);
    assert!(
        shard.infections[bacteria].level[journey.record] > 0.1,
        "the trigger floor must be met at evaluation"
    );
    assert_eq!(
        shard.infections[bacteria].stream[journey.record], stream_before_lift,
        "the lift must progress the same episode rather than replace it"
    );
    assert_eq!(
        shard.infections[bacteria].profile[journey.record], profile_before_lift,
        "the lift must preserve exact genotype identity"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria),
        schedule_before_lift,
        "the lift must not re-date the episode schedule"
    );
    shard.infections[bacteria].mark_restart_tracking(journey.record, 25_553, drug);
    shard.progress_infections(25_553, 0xD1A6_001A);
    assert!(
        shard.treatment_program.restart_triggered(
            shard.infections[bacteria].level[journey.record],
            shard.infections[bacteria].level_at_drug_cessation[journey.record],
        ),
        "the production growth day must cross the configured restart trigger"
    );
    shard.daily_summary.begin_day(true);

    let (.., restarts, _) = shard.progress_treatment_tracking(25_554, 0x8f7);
    assert_eq!(
        restarts, 1,
        "the one-shot restart fires when active with a passing draw"
    );
    assert_eq!(
        shard.infections[bacteria].restart_window_assessed[journey.record],
        1
    );
    assert!(
        shard.infections[bacteria]
            .restart_tracking_records
            .is_empty(),
        "the fired restart leaves the frontier"
    );
    // The successful restart takes the same production output hooks as
    // an ordinary initiation: acquisition frontiers close first, B18 is
    // finalized from the surviving post-rule treatment state, and the
    // maintained B13/S58/S60/S68 stocks publish through the current-state
    // exchange.
    shard.treatments.rebuild_activity_snapshot();
    shard.finish_daily_flow_frontiers();
    shard.finish_current_treatment_outputs(25_554);
    let daily_log = publish_route_test_current_state_day(&mut shard, 25_554);
    let daily = daily_log.row(0).expect("restart daily row");
    assert_eq!(
        daily.scalar(DailyScalar::NewDrugInitiationsCount),
        1,
        "the restart publishes one distinct B18 person"
    );
    let current_log = shard.daily_summary_exchange.take_current_state_log();
    let current = current_log.row(0).expect("restart current-state row");
    assert_eq!(current.on_drug_by_drug().iter().sum::<u64>(), 1);
    assert_eq!(current.infected_on_drug_by_pair().iter().sum::<u64>(), 1);
    assert_eq!(current.infected_and_on_drug_people(), 1);
    assert_eq!(current.on_drug_by_region_drug().iter().sum::<u64>(), 1);
    // Return through a real production down-cross so the owned pair
    // sits in the fading band before the rejection probe below.
    let current_level = shard.infections[bacteria].level[journey.record];
    shard.infections[bacteria].antibiotic_effect[journey.record] = 0.0;
    shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
    shard.infections[bacteria].baseline_change[journey.record] = LINGERING_LEVEL - current_level;
    shard.progress_infections(25_555, 0xD1A6_000D);
    assert!(
        (0.0001..=INFECTION_EPS).contains(&shard.infections[bacteria].level[journey.record]),
        "the down-cross must re-enter the maintained band"
    );

    // Return through a real production down-cross; under corrected
    // upstream episode ownership the owned pair now REJECTS any
    // reacquisition, so the episode fields survive attached to the
    // retained record (no fresh replacement record can appear).
    let (_report, _stream) = apply_second_event(&mut shard, &journey, 25_557);
    let retained = shard
        .person_infections
        .find_bacteria(journey.person, bacteria)
        .expect("the retained owner")
        .record as usize;
    assert_eq!(
        retained, journey.record,
        "the owned episode keeps its record"
    );
    assert_eq!(shard.infections[bacteria].len(), 1);
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.stream[retained], stream_before_lift,
        "a rejected event never re-dates the episode"
    );
    assert_eq!(
        infection.profile[retained], profile_before_lift,
        "a rejected event never replaces the genotype"
    );
    assert_eq!(
        infection.restart_window_assessed[retained], 1,
        "the assessed one-shot frontier stays latched on the retained record"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria),
        schedule_before_lift,
        "a rejected event never re-dates the follow-up schedule"
    );
}

#[test]
fn lingering_contract_threshold_boundaries() {
    let bacteria = 0usize;
    // The acquisition-classification boundary is strict
    // `level > INFECTION_EPS`: the exact threshold value, its
    // predecessor, and every other positive level are owned episodes
    // that block; the successor is active (also blocks). Band states
    // are parked bit-exactly; the active state is produced by an exact
    // one-ulp production up-cross, so the maintained context stocks
    // stay production-coherent.
    let eps_successor = f64::from_bits(INFECTION_EPS.to_bits() + 1);
    let eps_predecessor = f64::from_bits(INFECTION_EPS.to_bits() - 1);
    for target in [eps_predecessor, INFECTION_EPS] {
        let (mut shard, program) = route_test_shard(64);
        let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
        park_at_exact_level(&mut shard, &journey, target, 25_551);
        let effect_before_rejection = shard.infections[bacteria].antibiotic_effect[journey.record];
        let (_report, _second_stream) = apply_second_event(&mut shard, &journey, 25_552);
        let infection = &shard.infections[bacteria];
        assert_eq!(infection.len(), 1, "target {target}: exactly one record");
        let record = shard
            .person_infections
            .find_bacteria(journey.person, bacteria)
            .expect("target {target}: one canonical owner")
            .record as usize;
        assert_eq!(
            record, journey.record,
            "target {target}: the owned record is retained, never replaced"
        );
        assert_eq!(
            infection.stream[record],
            record_stream_of(journey.fresh_stream),
            "target {target}: the owned record keeps its dating"
        );
        assert_eq!(
            infection.level[record].to_bits(),
            target.to_bits(),
            "target {target}: the owned record keeps its parked level"
        );
        assert_eq!(
            infection.antibiotic_effect[record], effect_before_rejection,
            "target {target}: rejection leaves the stored numerator unchanged"
        );
    }
    {
        let (mut shard, program) = route_test_shard(64);
        let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
        park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
        // Exact one-ulp up-cross: successor(INFECTION_EPS) differs by
        // exactly one ulp, so the arranged step is bit-exact and the
        // production crossing moves the record to active.
        step_to_exact_level(&mut shard, &journey, eps_successor, 25_552);
        let old_stream = shard.infections[bacteria].stream[journey.record];
        let (_report, _second_stream) = apply_second_event(&mut shard, &journey, 25_553);
        let infection = &shard.infections[bacteria];
        assert_eq!(infection.len(), 1, "successor(EPS): exactly one record");
        let record = shard
            .person_infections
            .find_bacteria(journey.person, bacteria)
            .expect("successor(EPS): one canonical owner")
            .record as usize;
        assert_eq!(
            infection.stream[record], old_stream,
            "successor(EPS): an above-EPS record must block"
        );
        assert_eq!(infection.level[record].to_bits(), eps_successor.to_bits());
    }
    // The physical-retirement boundary is exact zero (`next <= 0.0`,
    // `UCL/amr` 2e75f430): every positive value survives as the same
    // episode — including the old 0.0001 threshold, its successor, its
    // one-ulp predecessor, and the smallest positive double — and only
    // a step that clamps the level to exactly zero retires the record
    // through the production pop loop.
    let lower = 0.0001f64;
    let lower_successor = f64::from_bits(lower.to_bits() + 1);
    let lower_predecessor = f64::from_bits(lower.to_bits() - 1);
    for target in [lower, lower_successor, lower_predecessor, f64::MIN_POSITIVE] {
        let (mut shard, program) = route_test_shard(64);
        let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
        // Park directly at the exact bits (the helper's range check only
        // covers the maintained band; the ownership law itself must hold
        // for every positive level).
        shard.infections[bacteria].level[journey.record] = target;
        shard.infections[bacteria].baseline_change[journey.record] = 0.0;
        shard.infections[bacteria].antibiotic_effect[journey.record] = 0.0;
        shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
        shard.progress_infections(25_551, 0xD1A6_0006);
        let infection = &shard.infections[bacteria];
        assert_eq!(infection.len(), 1, "target {target}: the record survives");
        assert_eq!(
            infection.level[journey.record].to_bits(),
            target.to_bits(),
            "target {target}: the zero-growth step preserves the exact bits"
        );
        assert!(
            shard
                .acquisition_population
                .is_infected(bacteria, journey.person),
            "target {target}: the presence bit survives"
        );
        assert!(
            shard.infection_episode_present_predicate()(bacteria as u8, journey.person as u32),
            "target {target}: every positive level blocks reacquisition"
        );
    }
    {
        let (mut shard, program) = route_test_shard(64);
        let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
        park_at_exact_level(&mut shard, &journey, LINGERING_LEVEL, 25_551);
        // Arrange an antibiotic effect whose product with the level
        // scaling factor is bit-exactly the level itself, so the step
        // computes `level + 0 - level == 0.0` exactly: the clamp at
        // zero is the retirement boundary. Disable the steady-state
        // replacement so the pair becomes genuinely absent (the
        // route-test config replaces).
        shard.steady_state_clearance_replacement = false;
        let parked_level = shard.infections[bacteria].level[journey.record];
        let infection = &mut shard.infections[bacteria];
        infection.baseline_change[journey.record] = 0.0;
        infection.antibiotic_effect[journey.record] = 1.0;
        infection.response_multiplier[journey.record] = 1.0;
        shard.progress_infections(25_552, 0xD1A6_0003);
        assert_eq!(
            parked_level - parked_level.min(1.0),
            0.0,
            "the arranged step must reach exact zero"
        );
        assert_eq!(
            shard.infections[bacteria].len(),
            0,
            "an exact-zero step retires the record through production"
        );
        assert!(
            shard
                .person_infections
                .find_bacteria(journey.person, bacteria)
                .is_none(),
            "the canonical owner is gone"
        );
        assert!(
            !shard
                .acquisition_population
                .is_infected(bacteria, journey.person),
            "the presence bit is cleared by the real retirement"
        );
        assert_eq!(shard.active_infections_by_person[journey.person], 0);
        // The absent pair takes the ordinary fresh transaction next.
        let (_report, second_stream) = apply_second_event(&mut shard, &journey, 25_553);
        let infection = &shard.infections[bacteria];
        assert_eq!(infection.len(), 1, "the absent slot acquires fresh");
        assert_eq!(
            infection.level[0],
            program.bacteria_initial_level()[bacteria]
        );
        assert_eq!(infection.stream[0], record_stream_of(second_stream));
        assert_eq!(
            infection.antibiotic_effect[0], 0.0,
            "the fresh record starts with a zero stored numerator"
        );
    }
}
