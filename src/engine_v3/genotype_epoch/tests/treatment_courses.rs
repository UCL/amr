use super::*;

#[test]
fn switch_start_level_follows_routine_rule_by_identification_state() {
    // BL-08a-(d): the forced switch/restart start reuses the ROUTINE
    // initial-level rule. Unidentified (empiric information state):
    // exactly the plain initial level - the double dose is an
    // identified-infection mechanism and must never fire. Identified:
    // the routine double-dose draw applies with the switch's own
    // reconstructed draw.
    let people = 1usize;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let day = 25_004u64;
    let mut unidentified_doubles = 0usize;
    let mut identified_doubles = 0usize;
    for variant in 0u64..32 {
        let seed = 0x0D08A_D000_0000_0000u64 + variant;
        for identified in [false, true] {
            let (mut shard, program) = route_test_shard(people);
            reset_route_test_state(
                &mut shard,
                people,
                program.bacteria_count(),
                program.mechanism_count(),
            );
            reset_route_test_care(&mut shard, people);
            shard.treatments.enable_context_tracking();
            let record =
                push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
            shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
            increment_person_count(
                &mut shard.symptomatic_infections_by_person[0],
                &mut shard.symptomatic_people,
            );
            shard.symptomatic_records_by_bacteria[bacteria] += 1;
            if identified {
                let slot = shard.diagnostics.allocate();
                shard.diagnostics.initiate(slot, 25_001);
                shard.infections[bacteria].diagnostic_slot[record] = slot;
                shard.identified_infections_by_person[0] += 1;
                let profile_id = shard.infections[bacteria].profile[record];
                shard
                    .infection_genotypes
                    .retain_profile(bacteria, profile_id);
                shard.diagnostics.set_result(slot, profile_id, 0);
            }
            assert_eq!(
                shard.treatments.start_with_context(
                    0,
                    old_drug,
                    25_000,
                    1.0,
                    TreatmentUseContext::Empiric
                ),
                TreatmentStartOutcome::Started
            );
            shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
            for step in 1u64..=4 {
                shard.progress_treatment_tracking(25_000 + step, seed);
            }
            let current = shard.treatments.current_mask(0);
            assert_eq!(
                current.count_ones(),
                1,
                "variant {variant} identified {identified}"
            );
            let chosen = current.trailing_zeros() as usize;
            let level = shard
                .treatments
                .records_for_person(0)
                .find(|exposure| exposure.drug as usize == chosen)
                .map(|exposure| exposure.level)
                .expect("started exposure");
            let event_draw = splitmix64(
                seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ ((shard.global_start + 0) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0xBB67_AE85_84CA_A73B,
            );
            let response_draw = splitmix64(event_draw ^ 0xA54F_F53A_5F1D_36F1);
            let dose_draw = splitmix64(response_draw ^ 0x3C6E_F372_FE94_F82B);
            let expected = shard
                .treatment_program
                .initial_level_for_start(chosen, identified, dose_draw);
            assert_eq!(
                level.to_bits(),
                expected.to_bits(),
                "variant {variant} identified {identified} drug {chosen}"
            );
            let plain = shard.treatment_program.initial_levels()[chosen];
            if level > plain {
                if identified {
                    identified_doubles += 1;
                } else {
                    unidentified_doubles += 1;
                }
            }
        }
    }
    assert_eq!(
        unidentified_doubles, 0,
        "the double dose never fires for an unidentified switch"
    );
    assert!(
        identified_doubles > 0,
        "the sweep must exercise the identified double-dose branch"
    );
}

#[test]
fn switch_remark_reanchors_every_linked_record_without_level_guard() {
    // BL-08a-(d) core scenario: a whole-regimen replacement re-anchors
    // course tracking for EVERY linked record - the routine loop's own
    // person-wide semantics, INCLUDING records below EPS (the decided
    // level guard: none; the routine loop is the recorded authority).
    // The failed record's own re-anchor is unchanged in kind.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let co_bacteria = route_test_bacteria_idx("acinetobacter_baumannii");
    assert!(
        co_bacteria < e_coli,
        "fixture: the co-infection's tracking pass must precede the failing one"
    );
    let failed_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, e_coli, 0, 1, 0);
    shard.infections[e_coli].clinical_flags[failed_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[e_coli] += 1;
    let below_eps_record = push_route_test_infection(&mut shard, &program, 0, co_bacteria, 0, 0);
    shard.infections[co_bacteria].level[below_eps_record] = INFECTION_EPS / 2.0;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, old_drug, 25_000, 1.0, TreatmentUseContext::Empiric),
        TreatmentStartOutcome::Started
    );
    shard.infections[e_coli].mark_treatment_course(failed_record, 1.0, 1.0);
    shard.infections[co_bacteria].mark_treatment_course(below_eps_record, INFECTION_EPS / 2.0, 1.0);
    // The co-infection was already assessed on this course (no failure
    // declared), so only the failing record's assessment fires below.
    shard.infections[co_bacteria].treatment_failure_assessed[below_eps_record] = 1;
    let seed = 0x0D08A_D000_0000_0101u64;
    for step in 1u64..=3 {
        shard.progress_treatment_tracking(25_000 + step, seed);
    }
    // Before the assessment day: both clocks accrued (the co-infection
    // at 3 days, still assessed-flagged from its earlier course).
    assert_eq!(
        shard.infections[co_bacteria].days_on_treatment[below_eps_record],
        3
    );
    assert_eq!(
        shard.infections[co_bacteria].treatment_failure_assessed[below_eps_record],
        1
    );
    // Day 4: the failing record's assessment fires, the regimen is
    // replaced, and every linked record re-anchors.
    let overlap = shard.progress_treatment_tracking(25_004, seed);
    assert_eq!(overlap.1, 1, "the active-treatment failure is observed");
    assert_eq!(
        overlap.5, 0,
        "a restart frontier cannot be eligible while the person has current treatment"
    );
    assert_eq!(shard.treatments.current_mask(0).count_ones(), 1);
    // The switch re-anchored BOTH records: clocks zeroed, failure flags
    // cleared, baselines re-set to each record's own current level -
    // including the below-EPS co-infection (no level guard).
    for (bacteria, record, level) in [
        (e_coli, failed_record, 1.0f64),
        (co_bacteria, below_eps_record, INFECTION_EPS / 2.0),
    ] {
        assert_eq!(
            shard.infections[bacteria].days_on_treatment[record], 0,
            "record {record} clock re-anchored"
        );
        assert_eq!(
            shard.infections[bacteria].treatment_failure_assessed[record], 0,
            "record {record} failure flag re-anchored"
        );
        assert_eq!(
            shard.infections[bacteria].level_at_treatment_start[record].to_bits(),
            level.to_bits(),
            "record {record} baseline re-anchored at its own current level"
        );
    }
}

#[test]
fn switch_remark_redraws_response_multiplier_for_every_record() {
    // BL-08a-(d) response-multiplier scope: EVERY re-marked record gets
    // a fresh draw (all re-marked records, not the failed record only).
    // One route fixture proves both records are re-marked with valid
    // multipliers; the independence sweep proves the two records draw
    // from distinct per-record streams (the routine loop's derivation
    // shape keyed by bacterium).
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let failed_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, e_coli, 0, 1, 0);
    shard.infections[e_coli].clinical_flags[failed_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[e_coli] += 1;
    let co_record = push_route_test_infection(&mut shard, &program, 0, klebsiella, 0, 0);
    shard.infections[klebsiella].treatment_failure_assessed[co_record] = 1;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    shard
        .treatments
        .start_with_context(0, old_drug, 25_000, 1.0, TreatmentUseContext::Empiric);
    shard.infections[e_coli].mark_treatment_course(failed_record, 1.0, 1.0);
    shard.infections[klebsiella].mark_treatment_course(co_record, 0.5, 1.0);
    shard.infections[klebsiella].treatment_failure_assessed[co_record] = 1;
    let seed = 0x0D08A_D000_0000_0202u64;
    for step in 1u64..=4 {
        shard.progress_treatment_tracking(25_000 + step, seed);
    }
    assert_eq!(shard.treatments.current_mask(0).count_ones(), 1);
    let standard = program.drug_activity_to_bacteria_level_multiplier();
    // The set of multipliers the rule's draw can produce (derived from
    // the rule function itself, never from stored config values).
    let mut possible: Vec<u64> = Vec::new();
    for variant in 0u64..256 {
        let draw = splitmix64(0x5EED_0000_0000_0000u64 + variant);
        let bits = shard
            .treatment_program
            .response_multiplier(standard, draw)
            .to_bits();
        if !possible.contains(&bits) {
            possible.push(bits);
        }
    }
    assert!(
        possible.contains(&standard.to_bits()),
        "the sampling must cover the standard branch"
    );
    assert!(possible.len() >= 1);
    for (bacteria, record) in [(e_coli, failed_record), (klebsiella, co_record)] {
        let bits = shard.infections[bacteria].response_multiplier[record].to_bits();
        assert!(
            possible.contains(&bits),
            "record {record} holds a multiplier the rule's draw can produce"
        );
    }
    // Per-record streams: the routine derivation shape keyed by
    // bacterium yields different rule outcomes for different bacteria
    // on some base seed (the two records' re-draws are independent).
    if possible.len() > 1 {
        let mut independent = false;
        for variant in 0u64..64 {
            let base = splitmix64(0x0D08A_D000_0000_0300u64 + variant);
            let draw_a = splitmix64(
                base ^ (e_coli as u64).wrapping_mul(0xD1B5_4A32_D192_ED03) ^ 0x8EBC_6AF0_9C88_C6E3,
            );
            let draw_b = splitmix64(
                base ^ (klebsiella as u64).wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ 0x8EBC_6AF0_9C88_C6E3,
            );
            if shard
                .treatment_program
                .response_multiplier(standard, draw_a)
                != shard
                    .treatment_program
                    .response_multiplier(standard, draw_b)
            {
                independent = true;
                break;
            }
        }
        assert!(
            independent,
            "the per-record response streams must be independent across base draws"
        );
    }
}

#[test]
fn switch_clears_pending_restart_tracking_across_coinfections() {
    // BL-08a-(d) restart-state clearing: after a whole-regimen
    // replacement, pending restart assessments (which reference stopped
    // drugs of the replaced regimen) are cleared for every linked
    // record. The fixture arms a co-infection's restart frontier on the
    // day before the switch so the pre-switch on-drug auto-clear cannot
    // mask the rule.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let failed_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, e_coli, 0, 1, 0);
    shard.infections[e_coli].clinical_flags[failed_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[e_coli] += 1;
    let co_record = push_route_test_infection(&mut shard, &program, 0, klebsiella, 0, 0);
    shard.infections[klebsiella].level[co_record] = 0.5;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    shard
        .treatments
        .start_with_context(0, old_drug, 25_000, 1.0, TreatmentUseContext::Empiric);
    shard.infections[e_coli].mark_treatment_course(failed_record, 1.0, 1.0);
    let seed = 0x0D08A_D000_0000_0404u64;
    for step in 1u64..=3 {
        shard.progress_treatment_tracking(25_000 + step, seed);
    }
    // Arm the co-infection's restart frontier after the third day, so
    // only the switch's clearing can retire it (the pre-switch days
    // had the person on the drug and would have auto-cleared it).
    shard.infections[klebsiella].mark_restart_tracking(co_record, 25_003, old_drug);
    assert_ne!(
        shard.infections[klebsiella].restart_tracking_position[co_record],
        u32::MAX,
        "fixture: the co-infection frontier is armed"
    );
    shard.progress_treatment_tracking(25_004, seed);
    assert_eq!(shard.treatments.current_mask(0).count_ones(), 1);
    assert_eq!(
        shard.infections[klebsiella].restart_tracking_position[co_record],
        u32::MAX,
        "the switch clears the pending co-infection restart frontier"
    );
    assert_eq!(
        shard.infections[klebsiella].stopped_drug[co_record],
        u8::MAX
    );
}

#[test]
fn restart_start_applies_the_same_course_management_rules() {
    // BL-08a-(d) restart side: the restart start uses the routine
    // initial-level rule (unidentified here: no double dose) and the
    // person-wide re-mark loop re-anchors every linked record, not just
    // the restart record.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let restart_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, e_coli, 0, 1, 0);
    shard.infections[e_coli].clinical_flags[restart_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[e_coli] += 1;
    let co_record = push_route_test_infection(&mut shard, &program, 0, klebsiella, 0, 0);
    shard.infections[klebsiella].level[co_record] = 0.5;
    let preferred = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "nitrofurantoin")
        .unwrap();
    shard
        .treatments
        .start_with_context(0, preferred, 25_000, 1.0, TreatmentUseContext::Empiric);
    shard.infections[klebsiella].mark_treatment_course(co_record, 0.5, 1.0);
    shard.infections[klebsiella].treatment_failure_assessed[co_record] = 1;
    // Persistent infection: arm the restart frontier, stop the drug.
    shard.infections[e_coli].level[restart_record] = 3.0;
    // Cessation day 25_001: the one-shot window assessment then happens
    // on day 25_002 (elapsed 1) with exactly the scanned draw.
    shard.infections[e_coli].mark_restart_tracking(restart_record, 25_001, preferred);
    shard.infections[klebsiella].mark_restart_tracking(co_record, 25_001, preferred);
    assert!(shard.treatments.stop(0, preferred).is_some());
    let day = 25_002u64;
    let seed = (0u64..64)
        .find(|&seed| {
            let draw = splitmix64(
                seed ^ day.wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ ((shard.global_start + 0) as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                    ^ (e_coli as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            let co_draw = splitmix64(
                seed ^ day.wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ ((shard.global_start + 0) as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                    ^ (klebsiella as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            shard.treatment_program.restart_returned(draw)
                && shard.treatment_program.restart_returned(co_draw)
        })
        .expect("a seed with two concurrent restart returns exists");
    shard.progress_treatment_tracking(25_001, seed);
    assert_eq!(shard.infections[klebsiella].days_on_treatment[co_record], 1);
    shard.infections[klebsiella].level[co_record] = 3.0;
    let (result, initiation, _) =
        shard.progress_treatment_observation_actions_and_toxicity(day, seed);
    assert_eq!(result.5, 1, "the restart fires");
    assert_eq!(
        initiation.3, 0,
        "successful restart suppresses routine action"
    );
    assert_eq!(
        shard.infections[e_coli].stopped_drug[restart_record],
        u8::MAX,
    );
    assert_eq!(
        shard.infections[klebsiella].stopped_drug[co_record],
        u8::MAX
    );
    assert!(shard.treatments.has_current_drug(0, preferred));
    // Unidentified restart: exactly the plain initial level.
    let level = shard
        .treatments
        .records_for_person(0)
        .find(|exposure| exposure.drug as usize == preferred)
        .map(|exposure| exposure.level)
        .expect("started exposure");
    assert_eq!(
        level.to_bits(),
        shard.treatment_program.initial_levels()[preferred].to_bits(),
        "no double dose without identification"
    );
    // Person-wide re-mark: the co-infection's clock re-anchored too.
    assert_eq!(shard.infections[klebsiella].days_on_treatment[co_record], 0);
    assert_eq!(
        shard.infections[klebsiella].treatment_failure_assessed[co_record],
        0
    );
    assert_eq!(
        shard.infections[klebsiella].level_at_treatment_start[co_record].to_bits(),
        3.0f64.to_bits()
    );
}

#[test]
fn failure_switch_routes_through_ordinary_selector_and_replaces_regimen() {
    // Under BL-08a-(b), a declared failure forces an ordinary initiation.
    // Check that the entire current regimen stops and exactly one
    // replacement starts. Exclude the failing regimen and the 14-day
    // recently-used set. Record the start in the ordinary person-wide
    // course context. For an unidentified infection, compare the empiric
    // choice with the ordinary selector on the same person state and draw.
    // Hidden-organism potency or preference must not affect that choice.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, old_drug, 25000, 1.0, TreatmentUseContext::Empiric),
        TreatmentStartOutcome::Started
    );
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    let seed = 0x0B08A_B000_0000_0001u64;
    let day = 25004u64;
    for step in 1u64..=4 {
        let (result, routine_starts) = if step < 4 {
            (shard.progress_treatment_tracking(25000 + step, seed), None)
        } else {
            let (tracking, initiation, _) =
                shard.progress_treatment_observation_actions_and_toxicity(25000 + step, seed);
            (tracking, Some(initiation.3))
        };
        if step < 4 {
            assert_eq!(
                result.1, 0,
                "single-infection assessment timing is unchanged"
            );
            assert!(shard.treatments.has_current_drug(0, old_drug));
        } else {
            assert_eq!(
                result.1, 1,
                "the configured fourth tracking day assesses once"
            );
            assert_eq!(
                routine_starts,
                Some(0),
                "the forced switch suppresses routine action"
            );
        }
    }
    let event_draw = splitmix64(
        seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ ((shard.global_start + 0) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ 0xBB67_AE85_84CA_A73B,
    );
    assert!(
        !shard.treatment_program.no_second_line(bacteria, event_draw),
        "fixture seed must not draw the no-second-line stop"
    );
    let current_mask = shard.treatments.current_mask(0);
    assert_ne!(
        current_mask, 0,
        "the switch must have started a replacement"
    );
    assert_eq!(current_mask.count_ones(), 1, "exactly one replacement");
    let chosen = current_mask.trailing_zeros() as usize;
    assert_ne!(chosen, old_drug, "the failing drug must not be re-chosen");
    assert!(!shard.treatments.has_current_drug(0, old_drug));
    let stored_context = shard
        .treatments
        .records_for_person(0)
        .find(|exposure| exposure.drug as usize == chosen)
        .map(|exposure| exposure.context)
        .unwrap();
    assert_eq!(stored_context, TreatmentUseContext::Empiric);
    let availability_region = treatment_availability_region(
        shard.travel_population.current_region(0),
        shard.region_living_by_person[0],
    );
    let mut ordinary_context = shard.treatment_selection_context(0, day);
    assert_eq!(ordinary_context.identified_bacteria_mask, 0);
    assert!(ordinary_context.symptomatic_infection_present);
    assert!(
        ordinary_context.any_recent_treatment_failure,
        "the just-declared failure must document the escalation route"
    );
    ordinary_context.selection_trigger = TreatmentSelectionTrigger::TreatmentFailure;
    ordinary_context.trigger_exclusion_mask = bl08ab_drug_bit(old_drug);
    let available = shard.treatment_program.available_drug_masks(day)[availability_region as usize];
    let region = shard.travel_population.current_region(0) as usize;
    let hospitalized = shard.care_population.is_hospitalized(0);
    let mut scores = Vec::new();
    let mut weights = Vec::new();
    let profile_exchange = &shard.profile_exchange;
    let choice = shard
        .treatment_program
        .choose_drug(
            &program,
            ordinary_context,
            day,
            available,
            availability_region,
            splitmix64(event_draw ^ 0x3C6E_F372_FE94_F82B),
            &mut scores,
            &mut weights,
            |bacteria, drug| {
                profile_exchange.resistance_prevalence(region, bacteria, hospitalized, drug)
            },
        )
        .expect("the ordinary surface must offer a UTI candidate");
    assert_eq!(choice.drug as usize, chosen);
}

#[test]
fn routine_start_keeps_clock_zero_until_the_next_opening_observation() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.mark_treatment_context_dirty(0);
    shard.synchronize_treatment_contexts();

    let start_day = 25_000;
    let seed = 0x0B0C_0000_0000_0001;
    let (before, initiation, _) =
        shard.progress_treatment_observation_actions_and_toxicity(start_day, seed);
    assert_eq!(
        before.0, 0,
        "opening observation sees no pre-existing course"
    );
    assert_eq!(
        initiation.3, 1,
        "the real routine selector starts one course"
    );
    assert_eq!(
        shard.infections[bacteria].days_on_treatment[record], 0,
        "the reset day has zero completed response updates"
    );
    shard.treatment_initiation_index.remove_person(0);
    shard.treatments.rebuild_activity_snapshot();
    shard.daily_summary.begin_day(true);
    shard.progress_infections(start_day, seed);

    let assessment_day = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, shard.infections[bacteria].syndrome[record]);
    for completed in 1..assessment_day {
        let day = start_day + completed as u64;
        let (tracking, _, _) = shard.progress_treatment_observation_actions_and_toxicity(day, seed);
        assert_eq!(
            tracking.1, 0,
            "assessment must remain pending before N updates"
        );
        assert_eq!(
            shard.infections[bacteria].days_on_treatment[record],
            completed,
        );
        shard.treatment_initiation_index.remove_person(0);
        shard.treatments.rebuild_activity_snapshot();
        shard.daily_summary.begin_day(true);
        shard.progress_infections(day, seed);
    }
    let (due, _, _) = shard.progress_treatment_observation_actions_and_toxicity(
        start_day + assessment_day as u64,
        seed,
    );
    assert_eq!(due.1, 1, "opening S+N observes N completed updates");
}

#[test]
fn successful_forced_action_suppresses_same_day_routine_selection() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    shard.mark_treatment_context_dirty(0);
    shard.synchronize_treatment_contexts();

    shard.treatment_forced_action_by_person[0] = 1;
    let result = shard.progress_treatment_initiation(25_000, 0x0B0C_0000_0000_0002);
    assert_eq!(result.3, 0, "a forced action bars a second routine action");
    assert_eq!(shard.treatments.current_mask(0), 0);
}

#[test]
fn due_response_is_observed_before_same_day_routine_refresh() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    shard.treatments.start(0, drug, 25_000, 1.0);
    shard.routine_drug_override_for_test = Some(drug);
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[bacteria].level[record] = 0.1;
    shard.infections[bacteria].days_on_treatment[record] = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, 1)
        - 1;
    shard.mark_treatment_context_dirty(0);
    shard.synchronize_treatment_contexts();
    let (tracking, initiation, _) =
        shard.progress_treatment_observation_actions_and_toxicity(25_004, 0x0B0C_0000_0000_0010);
    assert_eq!(tracking.1, 1, "the due response is observed");
    assert_eq!(tracking.2, 0, "the improved infection does not fail");
    assert_eq!(
        initiation.3, 1,
        "routine selection then refreshes or replaces"
    );
    assert_eq!(shard.infections[bacteria].days_on_treatment[record], 0);
    assert_eq!(shard.treatments.current_mask(0), 1u64 << drug);

    let replacement = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "gentamicin")
        .unwrap();
    shard.routine_drug_override_for_test = Some(replacement);
    shard.infections[bacteria].level[record] = 0.1;
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[bacteria].days_on_treatment[record] = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, 1)
        - 1;
    let (tracking, initiation, _) =
        shard.progress_treatment_observation_actions_and_toxicity(25_008, 0x0B0C_0000_0000_0011);
    assert_eq!(tracking.1, 1);
    assert_eq!(
        initiation.3, 1,
        "routine replacement follows the observation"
    );
    assert_eq!(shard.treatments.current_mask(0), 1u64 << replacement);
    assert_eq!(shard.infections[bacteria].days_on_treatment[record], 0);
}

#[test]
fn component_cessation_censors_due_tracking_and_restart_waits_until_next_day() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    let first = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    let second = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "gentamicin")
        .unwrap();
    shard.treatments.start(0, first, 25_000, 1.0);
    shard.treatments.start(0, second, 25_000, 1.0);
    shard.infections[bacteria].level[record] = 1.0;
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[bacteria].days_on_treatment[record] = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, 1)
        - 1;
    assert!(shard.treatments.stop(0, first).is_some());
    shard.record_persistent_infections_after_drug_stop(0, first, 25_004);
    assert!(shard.treatments.has_current_drug(0, second));
    assert_eq!(
        shard.infections[bacteria].treatment_tracking_position[record], NO_TRACKING_POSITION,
        "stopping any component censors every linked due tracker"
    );
    let same_day = shard.progress_treatment_tracking(25_004, 0xCE55_A710);
    assert_eq!(same_day.1, 0, "cessation day has no response assessment");
    assert_eq!(same_day.5, 0, "cessation day has no restart action");
    assert_eq!(
        shard.infections[bacteria].restart_tracking_position[record], NO_TRACKING_POSITION,
        "remaining current treatment clears the unattributed restart frontier"
    );

    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    assert!(shard.treatments.stop(0, second).is_some());
    shard.record_persistent_infections_after_drug_stop(0, second, 25_005);
    let last_stop_day = shard.progress_treatment_tracking(25_005, 0xCE55_A711);
    assert_eq!(last_stop_day.5, 0);
    assert_ne!(
        shard.infections[bacteria].restart_tracking_position[record],
        NO_TRACKING_POSITION,
    );
    shard.progress_treatment_tracking(25_006, 0xCE55_A712);
    assert_eq!(
        shard.infections[bacteria].restart_tracking_position[record], NO_TRACKING_POSITION,
        "the first eligible next-day observation consumes the one-shot frontier"
    );
}

#[test]
fn due_response_is_recorded_before_same_day_toxicity_stop() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "gentamicin")
        .unwrap();
    shard.treatments.start(0, drug, 25_000, 1_000_000.0);
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[bacteria].level[record] = 0.1;
    shard.infections[bacteria].days_on_treatment[record] = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, 1)
        - 1;
    shard.treatment_initiation_index.remove_person(0);
    let (tracking, initiation, toxicity) =
        shard.progress_treatment_observation_actions_and_toxicity(25_004, 0x70A1_C170);
    assert_eq!(tracking.1, 1, "the due response is recorded first");
    assert_eq!(tracking.2, 0);
    assert_eq!(initiation.3, 0);
    assert_eq!(toxicity.2, 1, "toxicity then stops the current drug");
    assert_eq!(
        shard.infections[bacteria].treatment_tracking_position[record], NO_TRACKING_POSITION,
        "toxicity cleanup cannot erase the already counted observation"
    );
}

/// B23 `toxicity_drug_course_stop_events` through the real worker epoch
/// loop and the committed daily-summary exchange. Person 0 has one course
/// whose toxicity risk saturates, so the course stops and the same person
/// then dies of toxicity later in the same step. Person 1 survives with
/// two concurrent low-toxicity courses: the larger reservoir stops on day
/// t and the remaining course stops on day t+1. The committed rows must
/// therefore be (2, 1, 0): a survivor-only count gives 1 on day t, and a
/// per-person deduplication gives 0 on day t+1. Only the existing
/// one-most-toxic-course-per-person-day rule is exercised; no fixture
/// stops two courses for one person in one step.
#[test]
fn b23_toxicity_production_epoch_retains_same_day_death_stop_and_counts_courses() {
    const PEOPLE: usize = 3;
    const DAY: u64 = 25_550;
    let lethal = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "gentamicin")
        .unwrap();
    let larger = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    let smaller = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "nitrofurantoin")
        .unwrap();

    // Test-only parameter overlay: pin the threshold, remove ordinary
    // no-infection cessation, zero every other drug's toxicity, and give
    // the three fixture drugs exact daily reservoir inputs (level 10).
    // Survivor inputs are 4e-5 and 2e-5, so the combined risk exceeds the
    // 1e-5 threshold on day t while the largest vulnerability multiplier
    // (2.2 x 2.5 x 1.3) keeps the same-day death risk below 5e-4.
    let continuing = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "ciprofloxacin")
        .unwrap();
    let threshold = 0.000_01;
    let mut map = crate::config::PARAMETERS.clone();
    map.insert("toxicity_discontinuation_threshold".to_string(), threshold);
    map.insert(
        "random_drug_cessation_probability_if_no_active_infection".to_string(),
        0.0,
    );
    map.insert(
        "default_drug_toxicity_death_hazard_per_unit_level".to_string(),
        0.0,
    );
    for (name, hazard) in map.iter_mut() {
        if name.ends_with("_toxicity_death_hazard_per_unit_level") {
            *hazard = 0.0;
        }
    }
    for (drug, hazard_per_unit) in [(lethal, 1.0), (larger, 4.0e-6), (smaller, 2.0e-6)] {
        let name = DRUG_SHORT_NAMES[drug];
        map.insert(format!("drug_{name}_initial_level"), 10.0);
        map.insert(
            format!("drug_{name}_toxicity_death_hazard_per_unit_level"),
            hazard_per_unit,
        );
    }
    let store = crate::config::parameter_store_from_map_for_test(&map);
    let programs = CompiledScientificPrograms::from_store(&store, PEOPLE, 0.5, 64);
    let (mut shard, program) = route_test_shard_with_compiled_programs(
        programs,
        route_test_config(PEOPLE),
        true,
        true,
        crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
    );
    assert_eq!(
        shard.treatment_program.toxicity_discontinuation_threshold(),
        threshold
    );
    for (drug, input) in [(lethal, 10.0), (larger, 4.0e-5), (smaller, 2.0e-5)] {
        let level = shard.treatment_program.initial_levels()[drug];
        assert_eq!(level, 10.0, "the fixture pins the refilled course level");
        let actual = level * shard.treatment_program.toxicity_hazard_per_unit(drug);
        assert!(
            (actual - input).abs() <= input * 1e-12,
            "drug {drug} daily reservoir input {actual} must be {input}"
        );
    }

    // Tracked current-state fixture, as in
    // `route_test_shard_tracked_current_state`, so the production death
    // route can retire the person's treatment memberships exactly.
    reset_route_test_state(
        &mut shard,
        PEOPLE,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    enable_production_donor_index(&mut shard, PEOPLE, &program);
    reset_route_test_care(&mut shard, PEOPLE);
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
    exchange.prepare_log(3);
    shard.daily_summary_exchange = exchange;
    shard.seed_current_state_stocks();
    shard.immune_clearance = false;
    shard.steady_state_clearance_replacement = false;
    shard.microbiome_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.hospitalization = false;
    shard.acquisition_events = false;

    for (person, drug) in [(0usize, lethal), (1, larger), (1, smaller), (2, continuing)] {
        assert_eq!(shard.alive_by_person[person], 1);
        let prior_mask = shard.treatments.current_mask(person);
        assert_eq!(
            shard.treatments.start(person, drug, DAY as u32, 10.0),
            TreatmentStartOutcome::Started
        );
        shard.current_state_drug_started(person, drug, prior_mask);
        shard.mark_treatment_context_dirty(person);
    }
    for person in 0..PEOPLE {
        shard.treatment_initiation_index.remove_person(person);
    }

    let report = shard.run(GenotypeEpochRunConfig {
        passes: 3,
        epoch_start: DAY,
        seed: 0xB23_70C5_0000_0001,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 0,
    });
    assert_eq!(report.completed_passes, 3);
    assert_eq!(report.treatment_stops, 0, "no ordinary cessation competes");

    // Mechanism witnesses: the lethal course stopped and its person died
    // of toxicity in the same step; the survivor's two distinct courses
    // were each stopped for toxicity on separate days.
    assert_eq!(shard.alive_by_person[0], 0);
    assert_eq!(shard.death_cause_by_person[0], DEATH_CAUSE_DRUG_TOXICITY);
    assert_eq!(u64::from(shard.death_day_by_person[0]), DAY);
    assert_eq!(shard.alive_by_person[1], 1, "the low-risk survivor lives");
    assert_eq!(shard.treatments.current_mask(1), 0);
    assert_eq!(
        shard.treatments.toxicity_avoid_mask(1),
        (1u64 << larger) | (1u64 << smaller),
        "both survivor courses were stopped for toxicity"
    );

    assert_eq!(shard.alive_by_person[2], 1);
    assert_eq!(shard.treatments.current_mask(2), 1u64 << continuing);
    assert_eq!(shard.treatments.toxicity_avoid_mask(2), 0);
    let log = shard.daily_summary_exchange.take_log();
    assert_eq!(log.len(), 3);
    let committed = (0..3)
        .map(|row| {
            let row = log.row(row).unwrap();
            (
                row.epoch(),
                row.scalar(DailyScalar::DrugStopsDueToToxicity),
                row.scalar(DailyScalar::DeathsDrugToxicity),
            )
        })
        .collect::<Vec<_>>();
    assert_eq!(
        committed,
        [(DAY, 2, 1), (DAY + 1, 1, 0), (DAY + 2, 0, 0)],
        "B23 must retain the day-t stop of the person who died that day \
         and count the survivor's day-t+1 course stop again"
    );
    let total_stop_events = committed.iter().map(|&(_, stops, _)| stops).sum::<u64>();
    assert_eq!(total_stop_events, report.treatment_toxicity_stops);
    assert_eq!(
        total_stop_events, 3,
        "three stopped courses across two people are three events"
    );
    assert_eq!(report.deaths_drug_toxicity, 1);
}

#[test]
fn acute_and_long_overrides_assess_after_exact_completed_updates() {
    for (bacteria_name, syndrome, expected_day) in [
        ("escherichia_coli", 3u8, 3i32),
        ("helicobacter_pylori", 0u8, 6i32),
    ] {
        let (mut shard, program) = route_test_shard(1);
        reset_route_test_state(
            &mut shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(&mut shard, 1);
        shard.immune_clearance = false;
        shard.clinical_progression = false;
        shard.testing = false;
        let bacteria = route_test_bacteria_idx(bacteria_name);
        let record = push_route_test_infection_with_syndrome(
            &mut shard, &program, 0, bacteria, 0, syndrome, 0,
        );
        shard.infections[bacteria].level[record] = 1.0;
        shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
        assert_eq!(
            shard
                .treatment_program
                .treatment_failure_assessment_day(bacteria, syndrome),
            expected_day,
        );
        let start_day = 25_000u64;
        for completed in 1..=expected_day {
            shard.treatments.rebuild_activity_snapshot();
            shard.daily_summary.begin_day(true);
            shard.progress_infections(start_day + completed as u64 - 1, 0x0A11_DA7E);
            shard.treatment_initiation_index.remove_person(0);
            let (tracking, _, _) = shard.progress_treatment_observation_actions_and_toxicity(
                start_day + completed as u64,
                0x0A11_DA7E,
            );
            assert_eq!(
                tracking.1,
                u64::from(completed == expected_day),
                "{bacteria_name} assessment boundary",
            );
        }
    }
}

#[test]
fn forced_failure_and_restart_resets_share_the_s_plus_n_clock() {
    for restart in [false, true] {
        let (mut shard, program) = route_test_shard(1);
        reset_route_test_state(
            &mut shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(&mut shard, 1);
        shard.immune_clearance = false;
        shard.clinical_progression = false;
        shard.testing = false;
        let bacteria = route_test_bacteria_idx("escherichia_coli");
        let record =
            push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
        shard.infections[bacteria].level[record] = 1.0;
        let drug = DRUG_SHORT_NAMES
            .iter()
            .position(|&name| name == "amoxicillin")
            .unwrap();
        let mut context = shard.treatment_selection_context(0, 25_000);
        context.selection_trigger = if restart {
            TreatmentSelectionTrigger::Restart {
                preferred_drug: Some(drug as u8),
            }
        } else {
            TreatmentSelectionTrigger::TreatmentFailure
        };
        let response_draw = 0xF0AC_ED00 + u64::from(restart);
        let admission_draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
        assert!(shard.start_drug_for_tracked_infection(
            0,
            drug,
            25_000,
            response_draw,
            admission_draw,
            context,
        ));
        assert_eq!(shard.infections[bacteria].days_on_treatment[record], 0);
        let n = shard
            .treatment_program
            .treatment_failure_assessment_day(bacteria, 1);
        for completed in 1..=n {
            shard.treatments.rebuild_activity_snapshot();
            shard.daily_summary.begin_day(true);
            shard.progress_infections(25_000 + completed as u64 - 1, 0xF0AC_ED10);
            shard.treatment_initiation_index.remove_person(0);
            let (tracking, _, _) = shard.progress_treatment_observation_actions_and_toxicity(
                25_000 + completed as u64,
                0xF0AC_ED10,
            );
            assert_eq!(tracking.1, u64::from(completed == n));
        }
    }
}

#[test]
fn unsuccessful_restart_does_not_suppress_same_day_routine_selection() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    shard.mark_treatment_context_dirty(0);
    shard.synchronize_treatment_contexts();

    let stopped = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "nitrofurantoin")
        .unwrap();
    shard.infections[bacteria].level[record] = 1.0;
    shard.infections[bacteria].mark_restart_tracking(record, 25_000, stopped);
    shard.infections[bacteria].level[record] = 3.0;
    let day = 25_001u64;
    let seed = (0u64..64)
        .find(|&seed| {
            let draw = splitmix64(
                seed ^ day.wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ (shard.global_start as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                    ^ (bacteria as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            !shard.treatment_program.restart_returned(draw)
        })
        .expect("a no-return restart seed exists");
    let (tracking, result, _) =
        shard.progress_treatment_observation_actions_and_toxicity(day, seed);
    assert_eq!(tracking.5, 0, "the observed restart does not return");
    assert_eq!(shard.treatment_forced_action_by_person[0], 0);
    assert_eq!(
        result.3, 1,
        "no successful forced action leaves routine eligibility"
    );
}

#[test]
fn production_action_stage_expires_toxicity_avoidance_before_forced_selection() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "gentamicin")
        .expect("fixture requires gentamicin");
    let start_day = 25_000u64;
    shard.treatments.start(
        0,
        drug,
        start_day.min(u32::MAX as u64) as u32,
        shard.treatment_program.initial_levels()[drug],
    );
    shard
        .treatments
        .stop_for_toxicity(0, drug, start_day, &shard.treatment_program)
        .expect("fixture toxicity stop");
    let bit = 1u64 << drug;
    assert_ne!(shard.treatments.toxicity_avoid_mask(0) & bit, 0);
    let expiration_day = start_day
        + shard
            .treatment_program
            .toxicity_discontinuation_avoidance_days() as u64;
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    let current = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    shard
        .treatments
        .start(0, current, (expiration_day - 4) as u32, 1.0);
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[bacteria].days_on_treatment[record] = shard
        .treatment_program
        .treatment_failure_assessment_day(bacteria, 1)
        - 1;
    shard.progress_treatment_observation_actions_and_toxicity(expiration_day, 0xA70D_0001);
    assert_eq!(
        shard
            .forced_selection_toxicity_mask_for_test
            .expect("the due failure must enter forced selection")
            & bit,
        0,
        "failure/restart selection on the expiration day must see the expired mask"
    );
    assert_eq!(
        shard
            .treatment_selection_context(0, expiration_day)
            .toxicity_avoid_drug_mask
            & bit,
        0,
        "routine selection sees the same expiration-day mask"
    );
}

#[test]
fn identified_failure_switch_uses_reported_resistance_only_when_ast_ready() {
    // BL-08a-(b) identification-state split: an IDENTIFIED failure
    // switch runs the targeted branch of the ordinary surface. Reported
    // (AST) resistance excludes drugs only once the results are ready;
    // while AST is pending the reported-resistance mask is empty and
    // the underlying genotype resistance is invisible to the chooser.
    // Both fixtures use an all-mechanism genotype on the same draw
    // stream so the ONLY difference is AST readiness.
    let people = 1usize;
    let (mut pending_shard, program) = route_test_shard(people);
    let mechanism_count = program.mechanism_count();
    let all_mechanisms = if mechanism_count >= 64 {
        u64::MAX
    } else {
        (1u64 << mechanism_count) - 1
    };
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    let seed = 0x0B08A_B000_0000_0002u64;
    let day = 25004u64;
    let arm_identified_failure =
        |shard: &mut GenotypeShard, mechanism_mask: u64, set_result: bool| {
            reset_route_test_state(shard, people, program.bacteria_count(), mechanism_count);
            reset_route_test_care(shard, people);
            shard.treatments.enable_context_tracking();
            let record = push_route_test_infection_with_syndrome(
                shard,
                &program,
                0,
                bacteria,
                mechanism_mask,
                1,
                0,
            );
            shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
            increment_person_count(
                &mut shard.symptomatic_infections_by_person[0],
                &mut shard.symptomatic_people,
            );
            shard.symptomatic_records_by_bacteria[bacteria] += 1;
            assert_eq!(
                shard.treatments.start_with_context(
                    0,
                    old_drug,
                    25000,
                    1.0,
                    TreatmentUseContext::Targeted
                ),
                TreatmentStartOutcome::Started
            );
            shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
            let slot = shard.diagnostics.allocate();
            shard.diagnostics.initiate(slot, 25001);
            shard.infections[bacteria].diagnostic_slot[record] = slot;
            shard.identified_infections_by_person[0] += 1;
            if set_result {
                let profile_id = shard.infections[bacteria].profile[record];
                shard
                    .infection_genotypes
                    .retain_profile(bacteria, profile_id);
                shard.diagnostics.set_result(slot, profile_id, 0);
            }
            for step in 1u64..=4 {
                shard.progress_treatment_tracking(25000 + step, seed);
            }
            record
        };
    // Pending: identified, AST not ready.
    let pending_record = arm_identified_failure(&mut pending_shard, all_mechanisms, false);
    let event_draw = splitmix64(
        seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ ((pending_shard.global_start + 0) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ 0xBB67_AE85_84CA_A73B,
    );
    assert!(!pending_shard
        .treatment_program
        .no_second_line(bacteria, event_draw));
    let pending_context = pending_shard.treatment_selection_context(0, day);
    assert_eq!(pending_context.identified_bacteria_mask, 1u64 << bacteria);
    assert_eq!(
        pending_context.detected_resistance_drug_mask, 0,
        "AST pending reports no resistance to the chooser"
    );
    let pending_mask = pending_shard.treatments.current_mask(0);
    assert_eq!(pending_mask.count_ones(), 1);
    let pending_chosen = pending_mask.trailing_zeros() as usize;
    assert_eq!(
        pending_shard
            .treatments
            .records_for_person(0)
            .find(|exposure| exposure.drug as usize == pending_chosen)
            .map(|exposure| exposure.context)
            .unwrap(),
        TreatmentUseContext::Targeted,
        "an identified infection records the targeted course context"
    );
    let _ = pending_record;
    // Ready: identified, AST ready, a single narrow-spectrum
    // penicillinase mechanism (partial reported resistance) on the same
    // draw stream. The chooser must avoid every reported-resistant drug
    // while ordinary candidates remain.
    let (mut ready_shard, _) = route_test_shard(people);
    let narrow_penicillinase =
        1u64 << (ResistanceMechanism::EnzymeNarrowSpectrumGramNegativePenicillinase as usize);
    arm_identified_failure(&mut ready_shard, narrow_penicillinase, true);
    let ready_context = ready_shard.treatment_selection_context(0, day);
    assert_ne!(
        ready_context.detected_resistance_drug_mask, 0,
        "the narrow-spectrum penicillinase genotype must report some resistance"
    );
    let detected = ready_context.detected_resistance_drug_mask;
    let ready_mask = ready_shard.treatments.current_mask(0);
    assert_eq!(ready_mask.count_ones(), 1);
    assert_ne!(
        ready_mask,
        bl08ab_drug_bit(old_drug),
        "the ready fixture must actually switch (the old drug is both trigger-excluded and reported-resistant)"
    );
    let ready_chosen = ready_mask.trailing_zeros() as usize;
    assert_eq!(
        detected & bl08ab_drug_bit(ready_chosen),
        0,
        "an AST-ready failure switch never selects a reported-resistant drug"
    );
}

#[test]
fn helicobacter_no_second_line_stop_survives_switch_surface_repair() {
    // BL-08a-(b) preserved behaviour: the H. pylori no-second-line stop
    // is untouched by the ordinary-surface switch repair. When the
    // per-bacterium no-second-line draw fires, the whole regimen stops,
    // NO replacement is selected (the ordinary surface is never
    // consulted), and the event counts as an abandonment.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let bacteria = route_test_bacteria_idx("helicobacter_pylori");
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let co_bacteria = route_test_bacteria_idx("escherichia_coli");
    let co_record = push_route_test_infection(&mut shard, &program, 0, co_bacteria, 0, 0);
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, old_drug, 25000, 1.0, TreatmentUseContext::Empiric),
        TreatmentStartOutcome::Started
    );
    shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
    shard.infections[co_bacteria].mark_treatment_course(co_record, 1.0, 1.0);
    shard.infections[co_bacteria].treatment_failure_assessed[co_record] = 1;
    // H. pylori assessment day is >= 6; the draw must satisfy
    // no_second_line (probability 0.80).
    let day = 25006u64;
    let seed = (0u64..64)
        .find(|&seed| {
            let event_draw = splitmix64(
                seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (shard.global_start as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0xBB67_AE85_84CA_A73B,
            );
            shard.treatment_program.no_second_line(bacteria, event_draw)
        })
        .expect("a no-second-line seed exists in the first 64");
    let (_, _, failures, switches, no_second_line, restarts, _, routine_starts) =
        run_failure_window(&mut shard, day, seed);
    assert_eq!(failures, 1);
    assert_eq!(switches, 0, "the stop-without-rescue path selects nothing");
    assert_eq!(no_second_line, 1);
    assert_eq!(restarts, 0);
    assert_eq!(routine_starts, 0, "abandonment suppresses routine action");
    assert_eq!(
        shard.treatments.current_mask(0),
        0,
        "the whole regimen stops without a replacement"
    );
    for (tracked_bacteria, tracked_record) in [(bacteria, record), (co_bacteria, co_record)] {
        assert_eq!(
            shard.infections[tracked_bacteria].treatment_tracking_position[tracked_record],
            NO_TRACKING_POSITION,
            "stopping without rescue clears every linked treatment tracker"
        );
        assert_eq!(
            shard.infections[tracked_bacteria].days_on_treatment[tracked_record], -1,
            "stopping without rescue clears every linked treatment clock"
        );
    }
}

#[test]
fn concurrent_failures_are_recorded_before_one_action_without_index_clock_skew() {
    // Both records are due before this day starts. H. pylori's lower
    // bacteria index draws no second line, while the later record requires
    // rescue. The person-wide decision must retain both failure records and
    // perform one replacement; an early abandonment must not hide the
    // later failure or stop its rescue.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let helicobacter = route_test_bacteria_idx("helicobacter_pylori");
    let rescue_bacteria = route_test_bacteria_idx("mycoplasma_pneumoniae");
    assert!(
        helicobacter < rescue_bacteria,
        "fixture requires abandonment to be encountered first"
    );
    let helicobacter_record =
        push_route_test_infection(&mut shard, &program, 0, helicobacter, 0, 0);
    let rescue_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, rescue_bacteria, 0, 3, 0);
    shard.infections[rescue_bacteria].clinical_flags[rescue_record] |=
        INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[rescue_bacteria] += 1;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, old_drug, 25_000, 1.0, TreatmentUseContext::Empiric,),
        TreatmentStartOutcome::Started
    );
    for (failed_bacteria, failed_record) in [
        (helicobacter, helicobacter_record),
        (rescue_bacteria, rescue_record),
    ] {
        shard.infections[failed_bacteria].level[failed_record] = 1.0;
        shard.infections[failed_bacteria].mark_treatment_course(failed_record, 1.0, 1.0);
        let assessment_day = shard.treatment_program.treatment_failure_assessment_day(
            failed_bacteria,
            shard.infections[failed_bacteria].syndrome[failed_record],
        );
        shard.infections[failed_bacteria].days_on_treatment[failed_record] = assessment_day - 1;
    }
    let day = 25_006u64;
    let seed = (0u64..64)
        .find(|&seed| {
            let event_draw = splitmix64(
                seed ^ day.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (shard.global_start as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (helicobacter as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0xBB67_AE85_84CA_A73B,
            );
            shard
                .treatment_program
                .no_second_line(helicobacter, event_draw)
        })
        .expect("a no-second-line seed exists in the first 64");
    let result = shard.progress_treatment_tracking(day, seed);
    assert_eq!(result.1, 2, "both due records are assessed");
    assert_eq!(result.2, 2, "both failing bacteria are recorded");
    assert_eq!(result.3, 1, "one person-wide replacement is made");
    assert_eq!(
        result.4, 0,
        "the concurrent rescue requirement takes precedence over abandonment"
    );
    assert_ne!(
        shard.treatments.current_mask(0),
        0,
        "the replacement leaves the person on treatment"
    );
    let context = shard.treatment_selection_context(0, day);
    let expected_failures = (1u64 << helicobacter) | (1u64 << rescue_bacteria);
    assert_eq!(
        context.recent_failure_bacteria_mask & expected_failures,
        expected_failures,
        "failure history retains every same-day failing bacterium"
    );
    for (failed_bacteria, failed_record) in [
        (helicobacter, helicobacter_record),
        (rescue_bacteria, rescue_record),
    ] {
        assert_eq!(
            shard.infections[failed_bacteria].days_on_treatment[failed_record], 0,
            "the replacement re-anchors every tracker after assessment"
        );
    }
}

#[test]
fn concurrent_rescue_failures_do_not_hide_later_history_or_advance_its_clock() {
    // A successful switch for the first bacteria slab must wait until the
    // later due record has also been assessed. Otherwise the person-wide
    // re-mark erases that failure and the later slab increments its fresh
    // clock to one on the switch day.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let first_bacteria = route_test_bacteria_idx("escherichia_coli");
    let later_bacteria = route_test_bacteria_idx("klebsiella_pneumoniae");
    assert!(first_bacteria < later_bacteria);
    let first_record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, first_bacteria, 0, 1, 0);
    let later_record = push_route_test_infection(&mut shard, &program, 0, later_bacteria, 0, 0);
    shard.infections[first_bacteria].clinical_flags[first_record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[first_bacteria] += 1;
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "amoxicillin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, old_drug, 25_000, 1.0, TreatmentUseContext::Empiric,),
        TreatmentStartOutcome::Started
    );
    for (bacteria, record) in [
        (first_bacteria, first_record),
        (later_bacteria, later_record),
    ] {
        shard.infections[bacteria].level[record] = 1.0;
        shard.infections[bacteria].mark_treatment_course(record, 1.0, 1.0);
        let assessment_day = shard.treatment_program.treatment_failure_assessment_day(
            bacteria,
            shard.infections[bacteria].syndrome[record],
        );
        shard.infections[bacteria].days_on_treatment[record] = assessment_day - 1;
    }
    let day = 25_004u64;
    let result = shard.progress_treatment_tracking(day, 0x0B08_A000_0000_0003);
    assert_eq!(
        result.1, 2,
        "both due records are assessed before the switch"
    );
    assert_eq!(result.2, 2, "both rescue-required failures are recorded");
    assert_eq!(result.3, 1, "one person-wide replacement is made");
    assert_eq!(result.4, 0);
    let context = shard.treatment_selection_context(0, day);
    let expected_failures = (1u64 << first_bacteria) | (1u64 << later_bacteria);
    assert_eq!(
        context.recent_failure_bacteria_mask & expected_failures,
        expected_failures,
        "the first switch does not erase later failure history"
    );
    for (bacteria, record) in [
        (first_bacteria, first_record),
        (later_bacteria, later_record),
    ] {
        assert_eq!(
            shard.infections[bacteria].days_on_treatment[record], 0,
            "every tracker is re-anchored after the full assessment pass"
        );
    }
}

fn run_failure_window(
    shard: &mut GenotypeShard,
    day: u64,
    seed: u64,
) -> (u64, u64, u64, u64, u64, u64, u64, u64) {
    let mut totals = (0u64, 0u64, 0u64, 0u64, 0u64, 0u64);
    let mut routine_starts = 0u64;
    for step in 1u64..=(day - 25000) {
        let result = if 25000 + step == day {
            let (tracking, initiation, _) =
                shard.progress_treatment_observation_actions_and_toxicity(25000 + step, seed);
            routine_starts = initiation.3;
            tracking
        } else {
            shard.progress_treatment_tracking(25000 + step, seed)
        };
        totals.0 += result.0;
        totals.1 += result.1;
        totals.2 += result.2;
        totals.3 += result.3;
        totals.4 += result.4;
        totals.5 += result.5;
    }
    (
        totals.0,
        totals.1,
        totals.2,
        totals.3,
        totals.4,
        totals.5,
        0,
        routine_starts,
    )
}

#[test]
fn restart_fallback_selects_preferred_drug_only_through_ordinary_surface() {
    // BL-08a-(b) restart semantics at route level: the fallback runs
    // the ordinary surface under the Restart trigger. A previously
    // stopped drug that survives the ordinary scores (nitrofurantoin
    // under a UTI syndrome) is re-started; a stopped drug that does not
    // survive (meropenem: reserve, empiric context, no recent failure)
    // is never re-started through hidden-organism potency.
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.treatments.enable_context_tracking();
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut shard, &program, 0, bacteria, 0, 1, 0);
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard.symptomatic_infections_by_person[0],
        &mut shard.symptomatic_people,
    );
    shard.symptomatic_records_by_bacteria[bacteria] += 1;
    let preferred = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "nitrofurantoin")
        .unwrap();
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, preferred, 25000, 1.0, TreatmentUseContext::Empiric),
        TreatmentStartOutcome::Started
    );
    // Persistent infection at cessation: arm restart tracking exactly
    // as the production stop path would.
    shard.infections[bacteria].level[record] = 3.0;
    shard.infections[bacteria].mark_restart_tracking(record, 25000, preferred);
    assert!(shard.treatments.stop(0, preferred).is_some());
    assert!(!shard.treatments.on_any_current_drug(0));
    let day = 25002u64;
    let seed = (0u64..64)
        .find(|&seed| {
            let draw = splitmix64(
                seed ^ day.wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ ((shard.global_start + 0) as u64).wrapping_mul(0xE703_7ED1_A0B4_28DB)
                    ^ (bacteria as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
                    ^ 0x243F_6A88_85A3_08D3,
            );
            shard.treatment_program.restart_returned(draw)
        })
        .expect("a restart-returning seed exists in the first 64");
    let result = shard.progress_treatment_tracking(day, seed);
    assert_eq!(result.5, 1, "one restart must fire");
    assert!(shard.treatments.has_current_drug(0, preferred));
    assert_eq!(
        shard
            .treatments
            .records_for_person(0)
            .find(|exposure| exposure.drug as usize == preferred)
            .map(|exposure| exposure.context)
            .unwrap(),
        TreatmentUseContext::Empiric
    );
    // Variant B: the stopped drug does NOT survive the ordinary surface
    // (reserve under an empiric context with no recent failure); the
    // restart never re-starts it.
    let (mut shard_b, program_b) = route_test_shard(people);
    reset_route_test_state(
        &mut shard_b,
        people,
        program_b.bacteria_count(),
        program_b.mechanism_count(),
    );
    reset_route_test_care(&mut shard_b, people);
    shard_b.treatments.enable_context_tracking();
    let record_b =
        push_route_test_infection_with_syndrome(&mut shard_b, &program_b, 0, bacteria, 0, 1, 0);
    shard_b.infections[bacteria].clinical_flags[record_b] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut shard_b.symptomatic_infections_by_person[0],
        &mut shard_b.symptomatic_people,
    );
    shard_b.symptomatic_records_by_bacteria[bacteria] += 1;
    let reserve_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&name| name == "meropenem")
        .unwrap();
    assert_eq!(
        shard_b.treatments.start_with_context(
            0,
            reserve_drug,
            25000,
            1.0,
            TreatmentUseContext::Empiric
        ),
        TreatmentStartOutcome::Started
    );
    shard_b.infections[bacteria].level[record_b] = 3.0;
    shard_b.infections[bacteria].mark_restart_tracking(record_b, 25000, reserve_drug);
    assert!(shard_b.treatments.stop(0, reserve_drug).is_some());
    let result_b = shard_b.progress_treatment_tracking(day, seed);
    assert_eq!(result_b.5, 1, "the restart still fires");
    assert!(
        !shard_b.treatments.has_current_drug(0, reserve_drug),
        "a stopped drug that fails the ordinary surface is never re-started"
    );
    let current = shard_b.treatments.current_mask(0);
    if current != 0 {
        let chosen = current.trailing_zeros() as usize;
        assert_eq!(
            shard_b
                .treatments
                .records_for_person(0)
                .find(|exposure| exposure.drug as usize == chosen)
                .map(|exposure| exposure.context)
                .unwrap(),
            TreatmentUseContext::Empiric
        );
    }
}
