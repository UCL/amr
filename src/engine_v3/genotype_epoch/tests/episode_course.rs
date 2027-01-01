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
        let sample = shard.infections[b].profile[i];
        shard.infection_genotypes.retain_profile(b, sample);
        shard.diagnostics.order_ast(slot, day as u32 + 1, sample);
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

fn sti_fixture(name: &str) -> (GenotypeShard, Arc<V3ScientificProgram>, usize, usize) {
    let (mut shard, program, _) = course_fixture();
    reset_route_test_care(&mut shard, 2);
    let b = route_test_bacteria_idx(name);
    shard.infections[b].course_centre = Some(3.0);
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 8, 1);
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);
    (shard, program, b, i)
}

#[test]
fn sti_age_and_single_acquisition() {
    let (mut shard, _, _) = course_fixture();
    let b = route_test_bacteria_idx("mycoplasma_genitalium");
    shard.infections[b].course_centre = Some(3.);
    for (p, age) in [(0usize, sti::MIN_AGE - 1), (1, sti::MIN_AGE)] {
        shard.age_days_at_anchor_by_person[p] = age as i32 - 1;
    }
    for _ in 0..2 {
        shard.forced_infection_events_for_test = (0..2)
            .map(|p| {
                AcquisitionEvent::new_for_test(
                    p as u32,
                    b as u8,
                    shard.acquisition_population.context(p),
                    1234,
                )
            })
            .collect();
        shard.daily_summary.begin_day(true);
        shard.treatments.rebuild_activity_snapshot();
        shard.apply_acquisition_events(sti::FIRST, 55);
    }
    assert!(shard.person_infections.find_bacteria(0, b).is_none());
    assert!(shard.person_infections.find_bacteria(1, b).is_some());
    assert_eq!(shard.infections[b].len(), 1);
    assert_eq!(shard.infections[b].syndrome[0], 8);
    assert_eq!(shard.sti_summary.0[sti::MGEN][0], 1);
    assert_eq!(shard.sti_summary.0[sti::MGEN][9], 0);
}

#[test]
fn sti_silent_infection_persists_without_care_and_can_clear_on_incidental_treatment() {
    let (mut shard, _, b, i) = sti_fixture("mycoplasma_genitalium");
    shard.infections[b].course[i].immune_controlled = true;
    shard.infections[b].level[i] = 0.05;
    shard.infections[b].baseline_change[i] = 1.;
    shard.infections[b].clearance_duration_days[i] = 130;
    shard.testing = true;
    let report = shard.progress_infections(sti::FIRST + 130, 12);
    assert_eq!(report.bacterial_test_evaluations, 0);
    assert_eq!(shard.infections[b].level[i], 0.05);
    assert_eq!(shard.symptomatic_people, 0);
    assert!(!shard.infections[b].course[i].bloodstream_involvement);
    assert_eq!(shard.progress_sepsis_onset(sti::FIRST + 131, 555).0, 0);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&x| x == "doxycycline")
        .unwrap();
    shard.treatments.start(0, drug, sti::FIRST as u32 + 131, 1.);
    shard.current_state_drug_started(0, drug, 0);
    shard.treatments.rebuild_activity_snapshot();
    shard.infections[b].antibiotic_effect[i] = 3.;
    shard.progress_infections(sti::FIRST + 131, 12);
    assert_eq!(shard.infections[b].len(), 0);
    let counts = &shard.sti_summary.0[sti::MGEN];
    assert_eq!(counts[sti::INCIDENTAL + drug], 1);
    assert_eq!(counts[sti::DAYS + drug], 0);
    assert_eq!(counts[2], 0);
}

#[test]
fn sti_single_dose_has_no_opat_admission_refill_or_automatic_restart() {
    let day = sti::FIRST + 10;
    let (mut shard, _, b, i) = sti_fixture("neisseria_gonorrhoeae");
    symptomatic(&mut shard, b, i, day as u32 - 1);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&x| x == "ceftriaxone")
        .unwrap();
    assert!(shard.treatment_program.opat_admission(drug, 0));
    let context = shard.selection_for_indications(0, day, 1 << b);
    assert_eq!(context.identified_bacteria_mask, 0);
    assert!(shard.start_drug_for_tracked_infection(0, 1 << b, drug, day, 7, 0, context));
    assert!(!shard.care_population.is_hospitalized(0));
    shard.observe_course_days(day);
    shard.expire_planned_courses(day + 1);
    assert!(!shard.treatments.has_current_drug(0, drug));
    assert_eq!(shard.infections[b].course[i].treatment_drugs, 0);
    assert!(shard.infections[b].restart_tracking_records.is_empty());
    assert_eq!(shard.prescribing_indications(0, day + 1, 55), None);
    let counts = &shard.sti_summary.0[sti::GONORRHOEA];
    assert_eq!(counts[2], 1);
    assert_eq!(counts[22], 1);
    assert_eq!(counts[sti::DAYS + drug], 1);
    assert_eq!(counts[sti::STARTS + drug], 1);
}

#[test]
fn sti_recognised_chlamydia_plan_survives_clearance() {
    let day = sti::FIRST + 10;
    let (mut shard, _, b, i) = sti_fixture("chlamydia_trachomatis");
    symptomatic(&mut shard, b, i, day as u32 - 1);
    under_care_identify(&mut shard, b, i);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&x| x == "doxycycline")
        .unwrap();
    let context = shard.selection_for_indications(0, day, 1 << b);
    assert_eq!(context.identified_bacteria_mask, 1 << b);
    assert!(shard.start_drug_for_tracked_infection(0, 1 << b, drug, day, 7, 0, context));
    shard.treatments.rebuild_activity_snapshot();
    // Isolate the end-date rule from the separate random slow-response draw.
    shard.infections[b].response_multiplier[i] = 1.0;
    shard.infections[b].antibiotic_effect[i] = 4.;
    shard.progress_infections(day, 29);
    assert_eq!(shard.infections[b].len(), 0);
    for d in 0..7 {
        shard.expire_planned_courses(day + d);
        assert!(shard.planned_courses.holds(0, drug));
        assert!(shard.treatments.has_current_drug(0, drug));
        shard.observe_course_days(day + d);
    }
    shard.expire_planned_courses(day + 7);
    assert!(!shard.treatments.has_current_drug(0, drug));
    assert_eq!(shard.sti_summary.0[sti::CHLAMYDIA][sti::DAYS + drug], 7);
    assert_eq!(shard.sti_summary.0[sti::CHLAMYDIA][24], 1);
}

#[test]
fn sti_early_syphilis_depot_does_not_change_ordinary_penicillin() {
    let day = sti::FIRST + 10;
    let (mut shard, _, b, i) = sti_fixture("treponema_pallidum");
    symptomatic(&mut shard, b, i, day as u32 - 1);
    under_care_identify(&mut shard, b, i);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&x| x == "penicillin_g")
        .unwrap();
    let context = shard.selection_for_indications(0, day, 1 << b);
    assert!(shard.start_drug_for_tracked_infection(0, 1 << b, drug, day, 7, 0, context));
    shard.treatments.start(1, drug, day as u32, 10.);
    shard.treatments.stop(1, drug);
    shard.expire_planned_courses(day + 1);
    shard.treatments.decay_and_refill(&shard.treatment_program);
    assert_eq!(shard.treatments.current_mask(0), 0);
    assert!(shard.treatments.records_for_person(0).next().unwrap().level > 0.0);
    assert_eq!(
        shard.treatments.records_for_person(1).next().unwrap().level,
        0.
    );
    for _ in 1..sti::DEPOT_DAYS {
        shard.treatments.decay_and_refill(&shard.treatment_program);
    }
    assert_eq!(
        shard.treatments.records_for_person(0).next().unwrap().level,
        0.
    );
}

// Stage 4B(ii). Exercise the same sparse episode and prescription code as a run.
fn joint_fixture() -> (GenotypeShard, usize, usize, u64) {
    let (mut shard, program, _) = course_fixture();
    reset_route_test_care(&mut shard, 2);
    let b = route_test_bacteria_idx("staphylococcus_aureus");
    shard.infections[b].course_centre = Some(3.);
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, bone::SITE, 1);
    let day = sti::FIRST + 10;
    let stream = (0..10000)
        .find(|&x| {
            bone::intended_days(x) == Some(42) && (1..42).all(|j| !bone::interrupted(x, day + j))
        })
        .unwrap();
    shard.infections[b].stream[i] = stream;
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);
    shard.joints.acquire((0, b, stream), bone::SITE);
    (shard, b, i, day)
}

#[test]
fn bone_joint_switch_discharge_and_clearance_preserve_one_deadline() {
    let (mut s, b, i, start) = joint_fixture();
    symptomatic(&mut s, b, i, start as u32 - 1);
    s.infections[b].course[i].contact = course::Contact::Consultation;
    let mut d = DRUG_SHORT_NAMES
        .iter()
        .position(|&x| x == "amoxicillin")
        .unwrap();
    assert!(s.care_population.admit(0, start));
    for j in 0..42 {
        let day = start + j;
        if j == 3 {
            assert!(s
                .care_population
                .discharge(0, s.age_days_at_anchor_by_person[0]));
        }
        s.expire_planned_courses(day);
        if j == 5 {
            s.replace_indications(0, 1 << b);
            assert!(!s.treatments.has_current_drug(0, d));
            d = DRUG_SHORT_NAMES
                .iter()
                .position(|&x| x == "doxycycline")
                .unwrap();
        }
        if j == 0 || j == 5 {
            let ctx = s.selection_for_indications(0, day, 1 << b);
            assert!(s.start_drug_for_tracked_infection(0, 1 << b, d, day, 2, 0, ctx));
        }
        assert!(s.planned_courses.holds(0, d));
        assert!(s.treatments.has_current_drug(0, d));
        s.observe_course_days(day);
        if j == 6 {
            s.treatments.rebuild_activity_snapshot();
            s.infections[b].response_multiplier[i] = 1.;
            s.infections[b].antibiotic_effect[i] = 4.;
            s.progress_infections(day, 53);
            assert_eq!(s.infections[b].len(), 0);
        }
    }
    s.expire_planned_courses(start + 42);
    s.observe_course_days(start + 42);
    assert!(!s.treatments.has_current_drug(0, d));
    let v = &s.joints.totals.0;
    assert_eq!(
        (v[11], v[12], v[13], v[14], v[17], v[43]),
        (42, 42, 35, 1, 1, 1)
    );
}

#[test]
fn bone_joint_quiet_control_prevents_new_sepsis_but_preserves_active_disease() {
    let (mut s, b, i, day) = joint_fixture();
    s.infections[b].level[i] = 0.2;
    s.infections[b].course[i].immune_controlled = true;
    assert_eq!(s.progress_sepsis_onset(day, 9).0, 0);
    s.infections[b].course[i].bloodstream_involvement = true;
    assert_eq!(s.progress_sepsis_onset(day, 10).0, 1);
    let mut e = course::Episode::new(123, 1, 3.);
    e.immune_controlled = true;
    assert!(e.quiet_control(0));
    assert!(!e.quiet_control(INFECTION_CLINICAL_SEPSIS));
    assert!(!e.quiet_control(INFECTION_CLINICAL_SYMPTOMATIC));
    e.immune_controlled = false;
    assert!(!e.quiet_control(0));
}

#[test]
fn bone_joint_no_clinical_assessment_no_plan() {
    let (mut s, b, i, day) = joint_fixture();
    symptomatic(&mut s, b, i, day as u32 - 1);
    let ctx = s.selection_for_indications(0, day, 1 << b);
    assert!(s.start_drug_for_tracked_infection(0, 1 << b, 3, day, 2, 0, ctx));
    assert!(!s.planned_courses.holds(0, 3));
    assert_eq!(s.joints.totals.0[21], 1);
}

// Matched synthetic cohorts isolate progression from prescribing, access,
// sepsis and mortality. Effects are in model level units, not drug doses.
#[test]
fn bone_joint_matched_duration_scenarios() {
    const N: usize = 512;
    let (mut s, program) = route_test_shard(N);
    let b = route_test_bacteria_idx("staphylococcus_aureus");
    s.testing = false;
    s.steady_state_clearance_replacement = false;
    let mut results = Vec::new();
    for (duration, effect) in [
        (0, 0.),
        (14, 0.65),
        (42, 0.65),
        (14, 1.5),
        (42, 1.5),
        (14, 2.),
        (42, 2.),
    ] {
        reset_route_test_state(
            &mut s,
            N,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(&mut s, N);
        s.joints = Default::default();
        s.infections[b].course_centre = Some(3.);
        for p in 0..N {
            let i =
                push_route_test_infection_with_syndrome(&mut s, &program, p, b, 0, bone::SITE, 1);
            let stream = splitmix64(p as u64);
            let inf = &mut s.infections[b];
            inf.stream[i] = stream;
            inf.course[i] = course::Episode::new(stream, bone::SITE, 3.);
            inf.baseline_change[i] = 0.51;
            inf.clearance_base_log_odds[i] = -4.2;
            symptomatic(&mut s, b, i, sti::FIRST as u32);
            s.joints.acquire((p, b, stream), bone::SITE);
            s.joints
                .day((p, b, stream), 1, true, false, false, false, false, false);
        }
        s.seed_infection_context_stocks();
        for j in 0..112u64 {
            s.daily_summary.begin_day(true);
            let day = sti::FIRST + j;
            for i in 0..s.infections[b].len() {
                let inf = &mut s.infections[b];
                inf.antibiotic_effect[i] = if j < duration { effect } else { 0. };
                if j < duration {
                    s.joints
                        .treatment((inf.person[i] as usize, b, inf.stream[i]), 1, false);
                }
            }
            s.progress_infections(day, 2923 ^ day.rotate_left(17));
        }
        let v = &s.joints.totals.0;
        let cleared = v[34..40].iter().sum::<u64>();
        if effect >= 1.5 {
            assert_eq!(
                v[8], 0,
                "steady high activity must not cause symptom cycling"
            );
        }
        eprintln!("joint scenario {duration} {effect} cleared={cleared} lost={} recurrences={:?} resolution/control/clearance={:?}",v[7], &v[8..11], &v[22..40]);
        assert_eq!(cleared + s.infections[b].len() as u64, N as u64);
        results.push((cleared, v[8] + v[9] + v[10], v[7]));
    }
    assert!(results[0].2 > 0);
    assert!(results[0].1 > 0);
    assert!(results[2].0 > results[1].0);
    assert!(results[2].1 < results[1].1);
    assert!(results[4].1 < results[3].1);
    assert_eq!(results[5], (N as u64, 0, 0));
    assert_eq!(results[5], results[6]);
}

#[test]
fn bone_joint_interrupted_plan_releases_all_components() {
    let (mut s, b, i, day) = joint_fixture();
    let stream = (1..100000)
        .find(|&v| bone::intended_days(v).is_some() && bone::interrupted(v, day + 1))
        .unwrap();
    s.infections[b].stream[i] = stream;
    s.infections[b].course[i].contact = course::Contact::Consultation;
    symptomatic(&mut s, b, i, day as u32 - 1);
    let ctx = s.selection_for_indications(0, day, 1 << b);
    for d in [3, 6] {
        assert!(s.start_drug_for_tracked_infection(0, 1 << b, d, day, 2, 0, ctx));
        assert!(s.planned_courses.holds(0, d));
    }
    s.observe_course_days(day);
    s.expire_planned_courses(day + 1);
    s.observe_course_days(day + 1);
    assert_eq!(s.treatments.current_mask(0), 0);
    assert_eq!(s.infections[b].course[i].treatment_drugs, 0);
    let v = &s.joints.totals.0;
    assert_eq!((v[11], v[12], v[14], v[20], v[40]), (1, 2, 1, 1, 1));
}

#[test]
fn bone_joint_still_ill_at_planned_end_releases_hold_and_requests_review() {
    let (mut s, b, i, day) = joint_fixture();
    symptomatic(&mut s, b, i, day as u32 - 1);
    s.infections[b].course[i].contact = course::Contact::Consultation;
    s.infections[b].course[i].review_due = false;
    let ctx = s.selection_for_indications(0, day, 1 << b);
    assert!(s.start_drug_for_tracked_infection(0, 1 << b, 3, day, 2, 0, ctx));
    s.expire_planned_courses(day + 42);
    assert!(s.treatments.has_current_drug(0, 3));
    assert!(!s.planned_courses.holds(0, 3));
    assert!(s.infections[b].course[i].review_due);
    assert_eq!(s.joints.totals.0[14], 1);
}

fn cdi_fixture() -> (GenotypeShard, usize, usize, u64) {
    let (mut s, program, _) = course_fixture();
    reset_route_test_care(&mut s, 2);
    let b = route_test_bacteria_idx("clostridioides_difficile");
    assert_eq!(b, cdi::CDI);
    s.infections[b].course_centre = Some(3.);
    let i = push_route_test_infection_with_syndrome(&mut s, &program, 0, b, 0, 7, 1);
    s.seed_infection_context_stocks();
    s.daily_summary.begin_day(true);
    let day = sti::FIRST + 120;
    symptomatic(&mut s, b, i, day as u32 - 2);
    under_care_identify(&mut s, b, i);
    (s, b, i, day)
}

#[test]
fn cdi_oral_and_iv_vancomycin_have_distinct_effects_and_can_overlap() {
    let (mut s, b, _, day) = cdi_fixture();
    let ctx = s.selection_for_indications(0, day, 1 << b);
    assert_eq!(ctx.identified_bacteria_mask, cdi::BIT);
    assert!(s.treatment_program.opat_admission(cdi::VAN, 0));
    assert!(s.start_drug_for_tracked_infection(0, 1 << b, cdi::VAN, day, 21, 0, ctx));
    assert!(!s.care_population.is_hospitalized(0));
    assert!(s.treatments.reaches_infection(0, b, cdi::VAN));
    assert!(!s.treatments.reaches_infection(0, 13, cdi::VAN));
    assert!(!s.treatments.reaches_infection(0, 13, cdi::FID));
    let mut delta = 0.;
    let toxicity =
        s.treatments
            .apply_toxicity_inputs(day, &s.treatment_program, |_, x| delta += x, |_| {});
    assert_eq!(toxicity, 0);
    assert!(delta > 0.);
    assert!(s.treatments.join_iv(0));
    assert!(s.treatments.reaches_infection(0, b, cdi::VAN));
    assert!(s.treatments.reaches_infection(0, 13, cdi::VAN));
    s.expire_planned_courses(day + 10);
    assert!(s.treatments.has_current_drug(0, cdi::VAN));
    assert!(!s.treatments.reaches_infection(0, b, cdi::VAN));
    assert!(s.treatments.reaches_infection(0, 13, cdi::VAN));
}

#[test]
fn cdi_directed_courses_survive_recovery_and_end_without_systemic_tail() {
    let (mut s, b, i, day) = cdi_fixture();
    let ctx = s.selection_for_indications(0, day, 1 << b);
    assert!(s.start_drug_for_tracked_infection(0, 1 << b, cdi::VAN, day, 21, 0, ctx));
    s.treatments.rebuild_activity_snapshot();
    s.infections[b].response_multiplier[i] = 1.;
    s.infections[b].antibiotic_effect[i] = 4.;
    s.progress_infections(day, 33);
    assert_eq!(s.infections[b].len(), 0);
    for j in 0..10 {
        s.expire_planned_courses(day + j);
        assert!(s.treatments.has_current_drug(0, cdi::VAN));
        s.observe_course_days(day + j);
    }
    s.expire_planned_courses(day + 10);
    assert!(!s.treatments.has_current_drug(0, cdi::VAN));
    assert_eq!(s.treatments.active_mask(0), 0);
}

#[test]
fn cdi_recognition_reviews_other_drugs_and_preserves_active_indications() {
    let (mut s, b, i, day) = cdi_fixture();
    s.immunodeficient_by_person[0] = 0;
    s.cdi.begin_day(day, &[], |_| 0);
    for d in [3, 6] {
        let mask = s.treatments.current_mask(0);
        assert_eq!(
            s.treatments.start(0, d, day as u32, 1.),
            TreatmentStartOutcome::Started
        );
        s.current_state_drug_started(0, d, mask);
    }
    s.link_prescription(0, 1 << b, 3, 9);
    let other = s.treatments.current_mask(0);
    s.cdi.clinical(
        0,
        s.infections[b].stream[i],
        true,
        true,
        45 * 365,
        false,
        true,
        other,
    );
    s.review_cdi_prescriptions(day + 1);
    assert!(s.treatments.has_current_drug(0, 3));
    assert!(!s.treatments.has_current_drug(0, 6));
    s.review_cdi_prescriptions(day + 2);
    assert_eq!(&s.cdi.totals.0[24..26], &[1, 1]);
}

#[test]
fn cdi_unidentified_vancomycin_is_systemic_even_with_hidden_cdi() {
    let (mut s, _, _, day) = cdi_fixture();
    let ctx = s.selection_for_indications(0, day, 0);
    assert_eq!(ctx.identified_bacteria_mask, 0);
    assert!(s.start_drug_for_tracked_infection(0, 0, cdi::VAN, day, 8, 0, ctx));
    assert!(!s.treatments.has_oral(0));
    assert!(!s.treatments.reaches_infection(0, cdi::CDI, cdi::VAN));
    assert!(s.treatments.reaches_infection(0, 13, cdi::VAN));
}

#[test]
fn cdi_declining_risk_never_overwrites_an_active_record() {
    let (mut s, b, i, day) = cdi_fixture();
    s.cdi.begin_day(day, &[], |_| 0);
    s.cdi.clinical(
        0,
        s.infections[b].stream[i],
        true,
        true,
        45 * 365,
        false,
        true,
        0,
    );
    s.cdi.clinical(
        0,
        s.infections[b].stream[i],
        false,
        true,
        45 * 365,
        false,
        true,
        0,
    );
    s.cdi.begin_day(day + 1, &[], |_| 0);
    let seed = (0..100000)
        .find(|&n| !s.cdi.challenges(n, |_| 0.).is_empty())
        .unwrap();
    let stream = s.infections[b].stream[i];
    s.apply_acquisition_events(day + 1, seed);
    assert_eq!(s.infections[b].len(), 1);
    assert_eq!(s.infections[b].stream[i], stream);
}

// Stage 4C(i): exercise the actual onset and recovery stages. Only this
// fixture makes eligible transitions certain, independent of calibration.
const SEPSIS_DAY: u64 = 33_580;

fn sepsis_gap_fixture() -> (GenotypeShard, Arc<V3ScientificProgram>, usize, usize) {
    let (mut s, program, b) = course_fixture();
    reset_route_test_care(&mut s, 2);
    let mut params = crate::config::PARAMETERS.clone();
    for name in ["escherichia_coli", "klebsiella_pneumoniae"] {
        params.insert(format!("{name}_sepsis_baseline_log_odds"), 1000.0);
    }
    params.insert("sepsis_minimum_duration_days".into(), 1.0);
    params.insert("sepsis_recovery_base_log_odds_per_day".into(), 1000.0);
    let store = crate::config::parameter_store_from_map_for_test(&params);
    s.clinical_program = Arc::new(ClinicalProgressionProgram::from_store(&store));
    s.clinical_progression = true;
    let i = push_route_test_infection_with_syndrome(&mut s, &program, 0, b, 0, 1, 0);
    s.seed_infection_context_stocks();
    s.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());
    for inf in &mut s.infections {
        inf.enable_output_activity_tracking();
    }
    s.daily_summary.begin_day(true);
    assert_eq!(s.progress_sepsis_onset(SEPSIS_DAY, 1).1, 1);
    assert_eq!(
        s.daily_summary
            .scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        1
    );
    assert_eq!(s.progress_sepsis_recovery(SEPSIS_DAY, 2).1, 0);
    s.daily_summary.begin_day(true);
    assert_eq!(s.progress_sepsis_onset(SEPSIS_DAY + 1, 3).1, 0);
    assert_eq!(s.progress_sepsis_recovery(SEPSIS_DAY + 1, 4).1, 1);
    s.reconcile_recovered_clinical_episodes();
    assert_eq!(s.sepsis_people, 0);
    assert_eq!(s.sepsis_records_by_bacteria[b], 0);
    assert_eq!(s.sepsis_infections_by_person[0], 0);
    assert!(!s.infections[b].ill(i));
    (s, program, b, i)
}

fn sepsis_patches(s: &mut GenotypeShard) -> impl Fn(u64, DailyClinicalEpisodeCount) -> u64 {
    let report = s.clinical_episode_outputs.take().unwrap().finish_horizon();
    move |offset, field| {
        report
            .patches
            .iter()
            .filter(|p| u64::from(p.epoch) == SEPSIS_DAY + offset && p.field == field)
            .map(|p| p.count)
            .sum()
    }
}

#[test]
fn sepsis_gap_one_clear_day_keeps_clock_and_original_effective_therapy_bucket() {
    let (mut s, _, b, i) = sepsis_gap_fixture();
    let now = SEPSIS_DAY + 2;
    s.daily_summary.begin_day(true);
    assert_eq!(s.progress_sepsis_onset(now, 5).1, 0);
    assert_eq!(
        (
            s.sepsis_people,
            s.sepsis_infections_by_person[0],
            s.sepsis_records_by_bacteria[b]
        ),
        (1, 1, 1)
    );
    assert!(s.infections[b].ill(i));
    assert!(s.infections[b].course[i].treatment_review);
    assert!(s.acute_mortality.has_sepsis(0));
    assert_eq!(s.acute_mortality.max_sepsis_duration(0), 2);
    assert_eq!(
        s.progress_sepsis_recovery(now, 6).1,
        0,
        "a fresh active spell still has its minimum duration"
    );
    let day = publish_daily_summary(&mut s, now);
    let row = day.row(0).unwrap();
    assert_eq!(row.scalar(DailyScalar::SepsisEpisodeOnsetPeopleCount), 0);
    assert_eq!(row.by_bacteria(DailyBacteriaCount::NewSepsisCases)[b], 0);
    route_test_start_drug(&mut s, 0, 0);
    s.infections[b].output_effective_drug_mask.as_mut().unwrap()[i] = 1;
    s.observe_clinical_effective_therapy(now);
    s.observe_clinical_effective_therapy(now);
    let count = sepsis_patches(&mut s);
    assert_eq!(
        count(0, DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic),
        1
    );
    assert_eq!(
        count(2, DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic),
        0
    );
    assert_eq!(
        count(0, DailyClinicalEpisodeCount::SepsisEffectiveTwoToThreeDays),
        1
    );
    assert_eq!(
        count(
            0,
            DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeTerminal
        ),
        0
    );
}

#[test]
fn sepsis_gap_two_clear_days_close_before_unrelated_therapy_and_allow_fresh_onset() {
    let (mut s, _, b, i) = sepsis_gap_fixture();
    s.infections[b].course[i].immune_controlled = true;
    assert_eq!(s.progress_sepsis_onset(SEPSIS_DAY + 2, 5).1, 0);
    assert!(!s.acute_mortality.has_sepsis(0));
    assert!(!s.infections[b].course[i].sepsis_open());
    route_test_start_drug(&mut s, 0, 0);
    s.infections[b].output_effective_drug_mask.as_mut().unwrap()[i] = 1;
    s.observe_clinical_effective_therapy(SEPSIS_DAY + 2);
    s.treatments.stop(0, 0).unwrap();
    s.infections[b].course[i].immune_controlled = false;
    s.daily_summary.begin_day(true);
    assert_eq!(s.progress_sepsis_onset(SEPSIS_DAY + 3, 6).1, 1);
    assert_eq!(s.acute_mortality.max_sepsis_duration(0), 0);
    assert_eq!(
        s.daily_summary
            .scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        1
    );
    let count = sepsis_patches(&mut s);
    assert_eq!(
        count(
            0,
            DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeRecovery
        ),
        1
    );
    assert_eq!(
        count(0, DailyClinicalEpisodeCount::SepsisEffectiveTwoToThreeDays),
        0
    );
    assert_eq!(
        count(3, DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic),
        1
    );
    assert_eq!(
        count(
            3,
            DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeCensoring
        ),
        1
    );
}

#[test]
fn sepsis_gap_different_bacterium_has_own_timing_but_one_person_episode() {
    let (mut s, program, b, i) = sepsis_gap_fixture();
    s.infections[b].course[i].immune_controlled = true;
    let other = route_test_bacteria_idx("klebsiella_pneumoniae");
    push_route_test_infection_with_syndrome(&mut s, &program, 0, other, 0, 1, 0);
    s.daily_summary.begin_day(true);
    assert_eq!(s.progress_sepsis_onset(SEPSIS_DAY + 2, 5).1, 1);
    assert_eq!(s.sepsis_people, 1);
    assert_eq!(s.sepsis_records_by_bacteria[other], 1);
    assert_eq!(
        s.daily_summary
            .scalar_for_test(DailyScalar::SepsisEpisodeOnsetPeopleCount),
        0
    );
    let count = sepsis_patches(&mut s);
    assert_eq!(
        count(
            0,
            DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeRecovery
        ),
        1
    );
    assert_eq!(
        count(2, DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic),
        1
    );
}

#[test]
fn low_level_update_is_monotone_and_respects_changes_in_treatment() {
    // The two input pairs reproduce the constant-coefficient examples
    // J1085 and J1251 from the first clinical review.
    for (growth, activity) in [
        (1.296, 3.375),
        (0.605, 2.25),
        (0.66, 1.615),
        (0.2, 0.4),
        (0.5, 1.0),
    ] {
        let mut previous = 0.0;
        for n in 1..=2_000 {
            let level = n as f64 / 1000.0;
            let actual = infection_level_step(level, growth, activity, 1.0, 10.0);
            assert!(actual + 1e-14 >= previous);
            let observed = adjusted_antibiotic_effect(level, activity, 1.0);
            assert!((actual - (level + growth - observed).max(0.0)).abs() < 1e-14);
            previous = actual;
        }
    }
    assert_eq!(infection_level_step(0.054, 1.296, 3.375, 1.0, 10.0), 0.0);
    assert_eq!(infection_level_step(0.054, 0.0, 3.375, 1.0, 10.0), 0.0);
    assert!(infection_level_step(0.054, 1.296, 0.0, 1.0, 10.0) > 1.0);
    assert_eq!(infection_level_step(2.0, 1.0, 1.5, 1.0, 10.0), 1.5);
}

#[test]
fn nonsevere_flag_tracks_clinical_state_and_does_not_use_an_unidentified_cause() {
    let (mut s, program, b) = course_fixture();
    reset_route_test_care(&mut s, 2);
    let i = push_route_test_infection_with_syndrome(&mut s, &program, 0, b, 0, 7, 1);
    symptomatic(&mut s, b, i, 1);
    assert!(s.treatment_initiation_context(0).nonsevere_community);
    assert!(s.treatment_selection_context(0, 10).nonsevere_community);
    s.severe_symptomatic_infections_by_person[0] = 1;
    assert!(!s.treatment_initiation_context(0).nonsevere_community);
    assert!(!s.treatment_selection_context(0, 10).nonsevere_community);
    s.severe_symptomatic_infections_by_person[0] = 0;
    for site in [4, 5, 6, 9] {
        s.infections[b].syndrome[i] = site;
        assert!(!s.treatment_initiation_context(0).nonsevere_community);
    }
    s.infections[b].syndrome[i] = 7;
    s.infections[b].course[i].bloodstream_involvement = true;
    assert!(s.treatment_initiation_context(0).nonsevere_community);
    s.infections[b].course[i].bloodstream_involvement_known = true;
    assert!(!s.treatment_initiation_context(0).nonsevere_community);
}

#[test]
fn failure_waits_for_access_and_rechecks_the_original_course_once() {
    let (mut s, program, b) = course_fixture();
    reset_route_test_care(&mut s, 2);
    let i = push_route_test_infection_with_syndrome(&mut s, &program, 0, b, 0, 1, 0);
    symptomatic(&mut s, b, i, 25000);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&n| n == "amoxicillin")
        .unwrap();
    s.treatments.start(0, drug, 25000, 1.0);
    s.infections[b].link_course(i, drug, 1.0);
    s.infections[b].days_on_treatment[i] =
        s.treatment_program.treatment_failure_assessment_day(b, 1) - 1;
    let stream = s.infections[b].stream[i];
    let seed = (0..1000)
        .find(|&x| regimen::access_draw(x, 25004, stream) > 0.05)
        .unwrap();
    let before = s.infections[b].level_at_treatment_start[i];
    let result = s.progress_treatment_tracking(25004, seed);
    assert_eq!((result.1, result.2), (0, 0));
    assert_eq!(s.infections[b].treatment_failure_assessed[i], 0);
    assert_eq!(s.infections[b].level_at_treatment_start[i], before);
    assert!(s.treatments.has_current_drug(0, drug));
    s.infections[b].course[i].has_sought_medical_attention = true;
    s.infections[b].level[i] = before * 0.4;
    let reviewed = s.progress_treatment_tracking(25005, seed);
    assert_eq!((reviewed.1, reviewed.2), (1, 0));
    assert_eq!(
        s.infections[b].course[i].contact,
        course::Contact::Reassessment
    );
    assert_eq!(s.progress_treatment_tracking(25006, seed).1, 0);
}

#[test]
fn cefuroxime_placement_depends_on_severity_before_drug_selection() {
    for severe in [false, true] {
        let (mut s, program, b) = course_fixture();
        reset_route_test_care(&mut s, 2);
        let i = push_route_test_infection_with_syndrome(&mut s, &program, 0, b, 0, 7, 0);
        symptomatic(&mut s, b, i, 25000);
        if severe {
            s.infections[b].clinical_flags[i] |= INFECTION_CLINICAL_SEVERE_SYMPTOMATIC;
            s.severe_symptomatic_infections_by_person[0] = 1;
        }
        let d = DRUG_SHORT_NAMES
            .iter()
            .position(|&x| x == "cefuroxime")
            .unwrap();
        let choice = s.treatment_selection_context(0, 35039);
        assert!(s.start_drug_for_tracked_infection(0, 1 << b, d, 35039, 5, 0, choice));
        assert_eq!(s.care_population.is_hospitalized(0), severe);
    }
}

#[test]
fn assessment_access_is_specific_to_the_episode_and_the_day() {
    let mut episode = course::Episode::new(1, 7, 3.0);
    assert_eq!(
        episode.failure_access(false, 0.05),
        course::FailureAccess::Deferred
    );
    assert_eq!(
        episode.failure_access(false, 0.049),
        course::FailureAccess::WithoutContact
    );
    assert!(!episode.has_sought_medical_attention);
    assert!(!episode.consulted());
    assert_eq!(
        episode.failure_access(true, 1.),
        course::FailureAccess::Inpatient
    );
    episode.has_sought_medical_attention = true;
    assert_eq!(
        episode.failure_access(false, 1.),
        course::FailureAccess::Scheduled
    );
    assert_eq!(episode.contact, course::Contact::Reassessment);
    assert_eq!(
        episode.failure_access(false, 1.),
        course::FailureAccess::Contact
    );
}

#[test]
fn severe_urinary_weight_uses_the_episode_at_review() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 2);
    assert!(!shard.selection_for_indications(0, 4, 1 << b).severe_uti);
    shard.infections[b].clinical_flags[i] |= INFECTION_CLINICAL_SEVERE_SYMPTOMATIC;
    assert!(shard.selection_for_indications(0, 4, 1 << b).severe_uti);
    assert!(!shard.selection_for_indications(0, 4, 0).severe_uti);
}

#[test]
fn ast_after_clearance_reviews_the_replacement_and_never_restarts() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    symptomatic(&mut shard, b, i, 2);
    under_care_identify(&mut shard, b, i);
    shard.seed_infection_context_stocks();
    let slot = shard.infections[b].diagnostic_slot[i];
    let original = course_drug("amoxicillin");
    let replacement = course_drug("cefuroxime");
    let day = 33590u64;
    shard.treatments.start(0, original, day as u32, 1.0);
    shard.link_prescription(0, 1 << b, original, 5);
    let profile = shard.infections[b].profile[i];
    shard.infection_genotypes.retain_profile(b, profile);
    shard.diagnostics.order_ast(slot, day as u32, profile);
    let episode = &mut shard.infections[b].course[i];
    episode.observed.entry = pathways::Entry::Community;
    episode.has_sought_medical_attention = true;
    episode.observed.diagnosis.panel = pathways::Panel::Ordered;
    shard.replace_indications(0, 1 << b);
    shard.treatments.start(0, replacement, day as u32 + 1, 1.0);
    shard.link_prescription(0, 1 << b, replacement, 6);
    shard.treatments.rebuild_activity_snapshot();
    shard.infections[b].antibiotic_effect[i] = 100.0;
    shard.progress_infections(day + 1, 1);
    assert!(shard.infections[b].len() == 0);
    assert_eq!(shard.diagnostics.active_records(), 0);
    assert_eq!(shard.complete_outstanding_ast(day + 1, 1), 0);
    assert_eq!(&shard.pathway_summary.1[..9], &[1, 1, 1, 0, 0, 0, 1, 0, 0]);
    // A deterministic reporting error flags the otherwise susceptible drug.
    let seed = (0..10000)
        .find(|&s| {
            shard
                .testing_program
                .result_error_mask(s, day + 2, shard.global_start, b)
                & (1 << replacement)
                != 0
        })
        .unwrap();
    let mut tx = TreatmentProgram::from_default_store();
    tx.recovered_ast_stop_probability = 1.0;
    shard.treatment_program = Arc::new(tx);
    assert_eq!(shard.complete_outstanding_ast(day + 2, seed), 1);
    assert_eq!(shard.complete_outstanding_ast(day + 2, seed), 0);
    assert_eq!(&shard.pathway_summary.1[..9], &[1, 1, 1, 0, 0, 1, 1, 0, 0]);
    assert!(shard.treatments.has_current_drug(0, replacement));
    assert_eq!(shard.review_recovered_ast(day + 3, 1), 1);
    assert_eq!(shard.review_recovered_ast(day + 4, 1), 0);
    assert_eq!(shard.treatments.current_mask(0), 0);
    assert_eq!(shard.infections[b].len(), 0);
    assert_eq!(shard.diagnostics.active_records(), 0);
}

#[test]
fn late_ast_cannot_stop_a_restart_or_a_new_episode_or_a_shared_course() {
    let (mut shard, program, b) = course_fixture();
    let drug = course_drug("amoxicillin");
    let mut tx = TreatmentProgram::from_default_store();
    tx.recovered_ast_stop_probability = 1.0;
    shard.treatment_program = Arc::new(tx);
    let report = |s: &mut GenotypeShard, stream, day| {
        let course = late_ast::CourseAtReport::new(0, b, stream, day, 1 << drug);
        s.ast_followup
            .reported(course, &[0.0; 64], 1 << drug, &s.testing_program);
    };
    shard.treatments.start(0, drug, 4, 1.0);
    report(&mut shard, 7, 3);
    assert_eq!(shard.review_recovered_ast(5, 1), 0);
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    shard.infections[b].course[i].treatment_drugs = 1 << drug;
    report(&mut shard, 7, 5);
    assert_eq!(shard.review_recovered_ast(6, 1), 0);
    let stream = shard.infections[b].stream[i];
    symptomatic(&mut shard, b, i, 6);
    report(&mut shard, stream, 6);
    assert_eq!(shard.review_recovered_ast(7, 1), 0);
    assert_eq!(shard.treatments.current_mask(0), 1 << drug);
}

#[test]
fn first_ast_order_tracks_the_same_panel_once_even_after_clearance() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    let day = crate::engine_v3::resistant_case_fatality::START;
    // Acquisition before the window is eligible if the first order is in it.
    symptomatic(&mut shard, b, i, day as u32 - 1);
    under_care_identify(&mut shard, b, i);
    let ep = &mut shard.infections[b].course[i];
    ep.observed.diagnosis.panel = pathways::Panel::Identified;
    ep.assess_contact(day as u32, INFECTION_CLINICAL_SYMPTOMATIC, false, 0.0);
    shard.seed_infection_context_stocks();
    shard.testing = true;
    shard.daily_summary.begin_day(true);
    let marker = course_drug("ceftriaxone");
    let report_day = shard.testing_program.scheduled_result_day(day as u32);
    let global = shard.global_start;
    // Find a real order with a marker error at reporting but not at ordering.
    let seed = (0..100_000)
        .find(|&seed| {
            let draw = splitmix64(
                seed ^ day.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (global as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ (b as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                    ^ 0x3C6E_F372_FE94_F82B,
            );
            let error =
                |t| shard.testing_program.result_error_mask(seed, t, global, b) & (1 << marker);
            unit_f64(draw) < 0.02 && error(day) == 0 && error(report_day) != 0
        })
        .unwrap();
    let profile = shard.infections[b].profile[i];
    let value = shard.infection_genotypes.profile(b, profile)[marker];
    let positive = shard.testing_program.result_value(value, true) > 0.0;
    assert_eq!(
        shard
            .progress_infections(day, seed)
            .resistance_tests_initiated,
        1
    );
    assert_eq!(shard.pathway_summary.2[35], 1);
    let slot = shard.infections[b].diagnostic_slot[i];
    assert!(!shard.diagnostics.result_profile(slot).is_valid());
    for t in day + 1..=report_day {
        assert_eq!(
            shard
                .progress_infections(t, seed)
                .resistance_tests_initiated,
            0
        );
    }
    assert!(shard.diagnostics.result_profile(slot).is_valid());
    assert_ne!(shard.diagnostics.result_error_mask(slot) & (1 << marker), 0);
    shard.infections[b].antibiotic_effect[i] = 100.0;
    shard.progress_infections(report_day + 1, seed);
    assert_eq!(shard.infections[b].len(), 0);
    shard.case_fatality.finish_due(
        day + 30,
        &[(day + 26) as u32],
        shard.daily_summary.case_fatality_counts_mut(),
        &mut shard.pathway_summary.2,
    );
    let expected = if positive {
        [1, 1, 1, 0, 0]
    } else {
        [1, 0, 0, 1, 1]
    };
    assert_eq!(shard.pathway_summary.2[35..40], expected);
}

#[test]
fn ast_uses_the_ordered_specimen_even_if_the_active_profile_changes() {
    let (mut shard, program, b) = course_fixture();
    let i = push_route_test_infection_with_syndrome(&mut shard, &program, 0, b, 0, 1, 1);
    under_care_identify(&mut shard, b, i);
    shard.seed_infection_context_stocks();
    let slot = shard.infections[b].diagnostic_slot[i];
    // Supply a distinct historical sample, releasing its active reference.
    let sample = shard
        .infection_genotypes
        .activate_mask(&program, b, 0x0040_0002);
    assert_ne!(sample, shard.infections[b].profile[i]);
    shard.infection_genotypes.retain_profile(b, sample);
    shard.diagnostics.order_ast(slot, 33580, sample);
    shard.infection_genotypes.deactivate(b, sample);
    shard.testing = true;
    assert_eq!(shard.progress_infections(33581, 88).resistance_results, 0);
    assert!(!shard.diagnostics.result_profile(slot).is_valid());
    assert_eq!(shard.progress_infections(33582, 89).resistance_results, 1);
    assert_eq!(shard.diagnostics.result_profile(slot), sample);
    assert_eq!(shard.progress_infections(33583, 90).resistance_results, 0);
}
