use super::*;

fn course_fixture() -> (GenotypeShard, Arc<V3ScientificProgram>, usize) {
    let (mut shard, program) = route_test_shard(2);
    let bacteria = BACTERIA_LIST
        .iter()
        .position(|&b| b == "escherichia_coli")
        .unwrap();
    let centre = shard.infections[bacteria]
        .course_centre
        .expect("general infection");
    for (b, name) in BACTERIA_LIST.iter().enumerate() {
        if matches!(
            *name,
            "helicobacter_pylori" | "mdr_mycobacterium_tuberculosis"
        ) {
            assert!(shard.infections[b].course_centre.is_none());
        }
    }
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.infections[bacteria].course_centre = Some(centre);
    shard.testing = false;
    shard.steady_state_clearance_replacement = false;
    shard.immune_clearance = false;
    (shard, program, bacteria)
}

fn symptomatic(shard: &mut GenotypeShard, b: usize, i: usize, day: u32) {
    let person = shard.infections[b].person[i] as usize;
    shard.infections[b].course[i].symptom_onset(day);
    shard.infections[b].clinical_flags[i] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[person],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[b] += 1;
}

#[test]
fn episode_recovery_preserves_identity_and_tests_then_allows_recurrence() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 2);
    under_care_identify(&mut shard, b, i);
    let old_slot = shard.infections[b].diagnostic_slot[i];
    let start = shard.infections[b].resistance_activity_eligible_day[i];
    shard.infections[b].clearance_duration_days[i] = 4;
    assert!(
        shard
            .treatment_initiation_context(0)
            .has_identified_symptomatic_infection
    );
    shard.infections[b].antibiotic_effect[i] = 0.8;
    shard.progress_infections(4, 123);
    assert_eq!(shard.symptomatic_people, 0);
    assert!(shard.infections[b].course[i].residual(
        shard.infections[b].level[i],
        shard.infections[b].clinical_flags[i]
    ));
    assert_eq!(shard.infections[b].diagnostic_slot[i], old_slot);
    assert!(
        !shard
            .treatment_initiation_context(0)
            .has_identified_symptomatic_infection
    );
    assert_eq!(
        shard
            .treatment_selection_context(0, 5)
            .identified_bacteria_mask,
        0
    );
    shard.infections[b].antibiotic_effect[i] = 0.0;
    shard.infections[b].baseline_change[i] = 0.8;
    for day in 5..=40 {
        shard.progress_infections(day, 101 + day);
        if shard.symptomatic_people != 0 {
            break;
        }
    }
    assert_eq!(shard.symptomatic_people, 1);
    assert!(shard.infections[b].course[i].most_recent_symptom_onset_day > 2);
    assert_eq!(
        shard.infections[b].resistance_activity_eligible_day[i],
        start
    );
    assert_eq!(shard.infections[b].len(), 1);
    assert!(
        shard
            .treatment_initiation_context(0)
            .has_identified_symptomatic_infection
    );
}

#[test]
fn secondary_blood_knowledge_changes_the_clinician_view_only() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 0);
    shard.infections[b].course[i].bloodstream_involvement = true;
    assert!(shard.active_syndromes_for_person(0).is_only(1));
    shard.infections[b].course[i].bloodstream_involvement_known = true;
    let mask = shard
        .treatment_selection_context(0, 1)
        .active_syndromes
        .mask();
    assert_eq!(mask, 1 | (1 << 3));
    assert_eq!(shard.infections[b].syndrome[i], 1);
    assert_eq!(shard.sepsis_people, 0);
}

#[test]
fn episode_swap_and_reacquisition_keep_history_with_the_correct_person() {
    let (mut shard, program, b) = course_fixture();
    let a = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 4, 1);
    let other = push_route_test_infection_with_syndrome(&mut shard, &program, 1, b, 0, 1, 1);
    shard.infections[b].course[other].has_sought_medical_attention = true;
    let slab = &mut shard.infections[b];
    slab.swap_remove(a);
    assert_eq!(slab.person[0], 1);
    assert!(slab.course[0].has_sought_medical_attention);
    assert!(!slab.course[0].bloodstream_involvement);
    let new = slab.push(
        0,
        77,
        0,
        0,
        slab.profile[0],
        1,
        0.1,
        0.5,
        1.0,
        3,
        -4.2,
        0,
        false,
        false,
        false,
    );
    assert!(!slab.course[new].has_sought_medical_attention);
    assert!(!slab.course[new].immune_controlled);
    assert_eq!(slab.course[new].most_recent_symptom_onset_day, u32::MAX);
}

#[test]
fn immune_control_retains_the_record_and_final_clearance_records_one_outcome() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 0);
    shard.immune_clearance = true;
    shard.seed_infection_context_stocks();
    shard.infections[b].clearance_base_log_odds[i] = 100.0;
    shard.infections[b].baseline_change[i] = 0.5;
    shard.progress_infections(1, 123);
    assert_eq!(shard.infections[b].len(), 1);
    assert_eq!(shard.infections[b].level[i], 0.25);
    assert!(shard.infections[b].course[i].immune_controlled);
    assert_eq!(shard.symptomatic_people, 0);
    assert_eq!(shard.course_by_syndrome[1].nonsevere_recovered, 0);
    shard.immune_clearance = false;
    shard.progress_infections(2, 124);
    assert_eq!(shard.infections[b].level[i], 0.25);
    let e = &shard.infections[b].course[i];
    assert_eq!(e.observed.residual_days, 2);
    shard.immune_clearance = true;
    // Same draw domain as production, choose a deterministic terminal event.
    let seed = (0..1000u64)
        .find(|&s| {
            unit_f64(splitmix64(
                s ^ (b as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9) ^ 0x2C2E_BA6A_E10A_6101,
            )) < 0.25
        })
        .unwrap();
    shard.acquisition_population.set_infected(b, 0, true);
    shard.progress_infections(3, seed);
    assert_eq!(shard.infections[b].len(), 0);
    let stats = &shard.course_by_syndrome[1];
    assert_eq!(stats.nonsevere_recovered, 1);
    assert_eq!(stats.nonsevere_without_antibiotic, 1);
    assert_eq!(stats.residual_days, 2);
    assert_eq!(stats.never_symptomatic_recovered, 0);
}

#[test]
fn no_community_testing_without_contact_and_pending_results_survive_recovery() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 25_550);
    shard.infections[b].clearance_duration_days[i] = 4;
    shard.testing = true;
    let day = 25_554;
    let denied = shard.progress_infections(day, 90);
    assert_eq!(denied.bacterial_test_evaluations, 0);
    let episode = &mut shard.infections[b].course[i];
    episode.assess_contact(day as u32 + 1, INFECTION_CLINICAL_SYMPTOMATIC, false, 0.0);
    let consulted = shard.progress_infections(day + 1, 91);
    assert_eq!(consulted.bacterial_test_evaluations, 1);
    if shard.infections[b].diagnostic_slot[i] == NO_DIAGNOSTIC_SLOT {
        under_care_identify(&mut shard, b, i);
    }
    let slot = shard.infections[b].diagnostic_slot[i];
    if shard.diagnostics.initiated_day(slot) == NO_DIAGNOSTIC_DAY {
        shard.diagnostics.initiate(slot, day as u32 + 1);
    }
    shard.infections[b].course[i].contact = course::Contact::None;
    shard.infections[b].antibiotic_effect[i] = 0.8;
    shard.progress_infections(day + 2, 92);
    shard.infections[b].antibiotic_effect[i] = 0.0;
    assert_eq!(shard.symptomatic_people, 0);
    shard.progress_infections(day + 3, 93);
    assert!(shard.diagnostics.result_profile(slot).is_valid());
    assert_eq!(
        shard
            .treatment_selection_context(0, day + 4)
            .identified_bacteria_mask,
        0
    );
}

// Stage 3B. Link the exposures explicitly, as the production start path does.
fn course_drug(name: &str) -> usize {
    DRUG_SHORT_NAMES.iter().position(|&n| n == name).unwrap()
}

#[test]
fn ordinary_treatment_continues_after_scheduled_review_and_uses_visible_stopping_information() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 10);
    let drug = course_drug("amoxicillin");
    let episode = &mut shard.infections[b].course[i];
    episode.assess_contact(11, INFECTION_CLINICAL_SYMPTOMATIC, false, 0.0);
    assert_eq!(shard.prescribing_indications(0, 11, 1), Some(1u64 << b));
    shard.treatments.start(0, drug, 11, 1.0);
    shard.link_prescription(0, 1 << b, drug, 5);
    let original = shard.infections[b].response_multiplier[i];
    shard.infections[b].days_on_treatment[i] = 2;
    shard.infections[b].course[i].assess_contact(14, INFECTION_CLINICAL_SYMPTOMATIC, false, 0.0);
    assert!(shard.infections[b].course[i].consulted());
    assert_eq!(shard.prescribing_indications(0, 14, 1), None);
    assert_eq!(shard.primary_cessation_infection(0, drug, 14), Some((b, i)));
    let region = shard.travel_population.current_region(0) as usize;
    assert_eq!(
        shard.stop_probability(0, (b, i)),
        shard
            .treatment_program
            .infection_cessation_probability(None, region, 1)
    );
    under_care_identify(&mut shard, b, i);
    assert_eq!(
        shard.stop_probability(0, (b, i)),
        shard
            .treatment_program
            .infection_cessation_probability(Some(b), region, 1)
    );
    shard.infections[b].course[i].review_due = true;
    shard.infections[b].course[i].assess_contact(15, INFECTION_CLINICAL_SYMPTOMATIC, false, 0.0);
    assert_eq!(shard.prescribing_indications(0, 15, 1), Some(1 << b));
    shard.link_prescription(0, 1 << b, drug, 94);
    assert_eq!(shard.infections[b].response_multiplier[i], original);
    assert_eq!(shard.infections[b].days_on_treatment[i], 2);
    // While the treated record still exists, clinical resolution changes
    // stopping decisions, even at a level that would otherwise fail assessment.
    shard.infections[b].clinical_flags[i] = 0;
    shard.infections[b].level[i] = 0.8;
    shard.infections[b].days_on_treatment[i] = 4;
    assert_eq!(shard.primary_cessation_infection(0, drug, 16), None);
    assert_eq!(shard.progress_treatment_tracking(16, 2).1, 0);
    assert!(shard.treatments.has_current_drug(0, drug));
}

#[test]
fn reported_ast_removes_only_the_incompatible_indication_and_protects_another_course() {
    let (mut shard, program, b) = course_fixture();
    let other = route_test_bacteria_idx("klebsiella_pneumoniae");
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    let j = push_route_test_infection_with_syndrome(&mut shard, &program, 0, other, 0, 3, 1);
    symptomatic(&mut shard, b, i, 1);
    symptomatic(&mut shard, other, j, 2);
    let drug = course_drug("amoxicillin");
    let alt = course_drug("ceftriaxone");
    shard.treatments.start(0, drug, 1, 1.0);
    shard.treatments.start(0, alt, 2, 1.0);
    shard.link_prescription(0, (1 << b) | (1 << other), drug, 1);
    shard.link_prescription(0, 1 << other, alt, 2);
    shard.infections[other].days_on_treatment[j] = 2;
    under_care_identify(&mut shard, b, i);
    let slot = shard.infections[b].diagnostic_slot[i];
    assert!(!shard.reconsider_existing(0, drug));
    assert_ne!(shard.infections[b].course[i].treatment_drugs, 0);
    // The original phenotype is susceptible. A reported positive due to an
    // error has the same effect on the current course as on new selection.
    let profile = shard.infections[b].profile[i];
    shard.infection_genotypes.retain_profile(b, profile);
    shard.diagnostics.set_result(slot, profile, 1 << drug);
    assert_ne!(
        shard
            .treatment_selection_context(0, 5)
            .detected_resistance_drug_mask
            & (1 << drug),
        0
    );
    assert!(!shard.reconsider_existing(0, drug));
    assert_eq!(shard.infections[b].course[i].treatment_drugs, 0);
    assert_eq!(shard.infections[other].days_on_treatment[j], 2);
    assert_eq!(shard.treatments.current_mask(0), (1 << drug) | (1 << alt));
    shard.link_prescription(0, 1 << b, drug, 2);
    shard.replace_indications(0, 1 << other);
    assert_eq!(shard.treatments.current_mask(0), 1 << drug);
    assert!(shard.reconsider_existing(0, drug));
    assert_eq!(shard.treatments.current_mask(0), 0);
    assert_eq!(
        shard.infections[b].restart_tracking_position[i],
        NO_TRACKING_POSITION
    );
}

#[test]
fn sepsis_without_ordinary_symptoms_qualifies_for_contact_and_testing() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    mark_route_test_infection_septic(&mut shard, 0, b, i);
    shard.infections[b].course[i].assess_contact(25550, INFECTION_CLINICAL_SEPSIS, false, 0.0);
    shard.infections[b].clearance_duration_days[i] = 6;
    shard.testing = true;
    let ctx = shard.treatment_selection_context(0, 25550);
    assert!(
        ctx.has_sepsis && !ctx.symptomatic_infection_present && ctx.active_syndromes.is_empty()
    );
    assert_eq!(shard.prescribing_indications(0, 25550, 9), Some(1 << b));
    assert_eq!(
        shard
            .progress_infections(25550, 7)
            .bacterial_test_evaluations,
        1
    );
}

#[test]
fn restart_waits_for_clinical_recurrence_on_final_day_and_never_redraws() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    let drug = course_drug("amoxicillin");
    shard.infections[b].level[i] = 0.08;
    shard.treatments.start(0, drug, 10, 1.0);
    shard.link_prescription(0, 1 << b, drug, 1);
    shard.treatments.stop(0, drug).unwrap();
    shard.record_persistent_infections_after_drug_stop(0, drug, 12);
    shard.infections[b].level[i] = 3.0;
    for day in 12..=16 {
        assert_eq!(shard.progress_treatment_tracking(day, 2).5, 0);
        assert_eq!(shard.infections[b].restart_window_assessed[i], 0);
        assert_ne!(
            shard.infections[b].restart_tracking_position[i],
            NO_TRACKING_POSITION
        );
    }
    symptomatic(&mut shard, b, i, 16);
    shard.progress_treatment_tracking(17, 2);
    assert_eq!(shard.infections[b].restart_window_assessed[i], 1);
    assert_eq!(
        shard.infections[b].restart_tracking_position[i],
        NO_TRACKING_POSITION
    );
    assert_eq!(shard.progress_treatment_tracking(18, 3).5, 0);
}

#[test]
fn inpatient_need_is_clinical_and_does_not_change_infection_counts() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    let eligible = |s: &GenotypeShard, sepsis: u8, drugs: u8| {
        s.care_program.discharge_allowed(
            regimen::needs_inpatient_care(&s.person_infections, &s.infections, 0),
            sepsis,
            drugs,
        )
    };
    assert!(eligible(&shard, 0, 0));
    symptomatic(&mut shard, b, i, 3);
    assert!(eligible(&shard, 0, 0));
    shard.infections[b].clinical_flags[i] |= INFECTION_CLINICAL_SEVERE_SYMPTOMATIC;
    assert!(!eligible(&shard, 0, 0));
    shard.infections[b].clinical_flags[i] = INFECTION_CLINICAL_SYMPTOMATIC;
    shard.infections[b].course[i].bloodstream_involvement_known = true;
    assert!(!eligible(&shard, 0, 0));
    shard.infections[b].clinical_flags[i] = 0;
    assert!(eligible(&shard, 0, 0));
    assert!(!eligible(&shard, 1, 0));
    assert!(!eligible(&shard, 0, 1));
    assert_eq!(shard.active_above_eps_infections_by_person[0], 1);
    for syndrome in [4, 5, 6] {
        shard.infections[b].course[i].bloodstream_involvement_known = false;
        shard.infections[b].syndrome[i] = syndrome;
        shard.infections[b].clinical_flags[i] = INFECTION_CLINICAL_SYMPTOMATIC;
        assert!(!eligible(&shard, 0, 0));
    }
}

#[test]
fn capacity_preserves_a_shared_drug_when_a_switch_cannot_release_a_slot() {
    let (mut shard, program, b) = course_fixture();
    let other = route_test_bacteria_idx("klebsiella_pneumoniae");
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    let j = push_route_test_infection_with_syndrome(&mut shard, &program, 0, other, 0, 3, 1);
    symptomatic(&mut shard, b, i, 1);
    symptomatic(&mut shard, other, j, 1);
    for drug in 0..3 {
        shard.treatments.start(0, drug, 3, 1.0);
    }
    shard.link_prescription(0, (1 << b) | (1 << other), 0, 1);
    shard.link_prescription(0, 1 << other, 1, 1);
    shard.link_prescription(0, 1 << other, 2, 1);
    assert!(!shard.can_replace(0, 1 << b));
    assert!(shard.can_replace(0, 1 << other));
    assert_eq!(
        shard.process_treatment_failure(b, 1 << b, 0, 7, 2),
        (false, false)
    );
    assert_eq!(shard.infections[b].course[i].treatment_drugs, 1);
    assert_eq!(shard.treatments.current_mask(0), 7);
}
