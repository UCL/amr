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
