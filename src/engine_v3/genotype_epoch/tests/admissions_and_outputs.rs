use super::*;

#[test]
fn hospital_entry_counts_once_with_two_infections_and_resets_daily() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    for name in ["escherichia_coli", "staphylococcus_aureus"] {
        let b = route_test_bacteria_idx(name);
        let r = push_route_test_infection(&mut shard, &program, 0, b, 0, 0);
        shard.infections[b].course[r].observed.entry = pathways::Entry::Community;
    }
    shard.daily_summary.begin_day(true);
    shard.pathway_admission(0, 33_580, false);
    let field = DailyScalar::HospitalAdmissionsOrdinary;
    assert_eq!(shard.daily_summary.scalar_for_test(field), 1);
    for name in ["escherichia_coli", "staphylococcus_aureus"] {
        let b = route_test_bacteria_idx(name);
        assert!(matches!(
            shard.infections[b].course[0].observed.entry,
            pathways::Entry::Admitted { drug: false, .. }
        ));
    }
    shard.daily_summary.begin_day(true);
    assert_eq!(shard.daily_summary.scalar_for_test(field), 0);
}

#[test]
fn serious_illness_survives_discharge_and_counts_each_person_once() {
    let store = crate::config::parameter_store().with_numeric_overrides_for_test(&[
        ("hospitalization_base_log_odds", 40.0),
        ("hospitalization_recovery_rate_per_day", 1.0),
        ("background_mortality_baseline_log_odds", -40.0),
        ("serious_illness_baseline_admission_probability", 1.0),
        ("serious_illness_infection_admission_probability", 1.0),
        ("serious_illness_duration_days", 30.0),
        ("serious_illness_excess_death_probability_per_day", 1.0),
    ]);
    let (mut shard, program) =
        route_test_shard_with_store_and_config(&store, route_test_config(3), false, false);
    reset_route_test_state(
        &mut shard,
        3,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 3);
    shard.discharge_blocking_drugs_by_person.fill(0);
    let day = 25_550;
    shard.daily_summary.begin_day(true);
    // Initialise before treatment placement, as the normal daily loop does.
    shard
        .care_population
        .initialize_timeline(day, 77, &shard.care_program, |_| true);
    let drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "meropenem")
        .unwrap();
    assert!(shard.apply_treatment_triggered_admission(2, drug, day, 0));
    assert!(!shard.apply_treatment_triggered_admission(2, drug, day, 0));
    assert!(!shard.serious_illness.contains(2));
    assert_eq!(shard.progress_hospitalization(day, 77).0.admissions, 2);
    for (field, count) in [
        (DailyScalar::HospitalAdmissionsOrdinary, 2),
        (DailyScalar::HospitalAdmissionsDrugTriggered, 1),
    ] {
        assert_eq!(shard.daily_summary.scalar_for_test(field), count);
    }
    shard.daily_summary.begin_day(true);
    assert_eq!(shard.serious_illness.len(), 2);
    // The first patient stays for treatment. The second is discharged.
    shard.discharge_blocking_drugs_by_person[0] = 1;
    shard.mark_care_dirty(0);
    shard.synchronize_care_contexts(day, 77);
    shard.progress_hospitalization(day + 1, 77);
    assert!(!shard.serious_illness.contains(2));
    assert!(shard.care_population.is_hospitalized(0));
    assert!(!shard.care_population.is_hospitalized(1));
    assert!(shard.serious_illness.contains(1));
    for organism in ["escherichia_coli", "staphylococcus_aureus"] {
        push_route_test_infection(
            &mut shard,
            &program,
            0,
            route_test_bacteria_idx(organism),
            0,
            0,
        );
    }
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);
    let deaths = shard.progress_mortality(day + 1, 77);
    assert_eq!(deaths.deaths_background, 2);
    assert_eq!(
        shard.daily_summary.external_counts_mut()[external::SERIOUS_EXCESS],
        2
    );
    assert_eq!(deaths.deaths_total, 2);
    assert_eq!(shard.serious_illness.len(), 0);
    for (field, count) in [
        (DailyScalar::InHospitalWithActiveInfection, 1),
        (DailyScalar::WithSeriousUnderlyingIllness, 2),
        (DailyScalar::InHospitalWithSeriousUnderlyingIllness, 1),
        (DailyScalar::DeathsBackgroundInHospital, 1),
        (
            DailyScalar::DeathsBackgroundInHospitalWithActiveInfection,
            1,
        ),
        (DailyScalar::DeathsInfectionInHospital, 0),
        (DailyScalar::DeathsWithSeriousUnderlyingIllness, 2),
    ] {
        assert_eq!(
            shard.daily_summary.scalar_for_test(field),
            count,
            "{field:?}"
        );
    }
}

#[test]
fn serious_illness_preserves_earlier_death_causes_and_does_not_double_count() {
    let store = crate::config::parameter_store().with_numeric_overrides_for_test(&[
        ("background_mortality_baseline_log_odds", 40.0),
        ("serious_illness_excess_death_probability_per_day", 1.0),
    ]);
    let (mut shard, program) =
        route_test_shard_with_store_and_config(&store, route_test_config(2), false, false);
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 2);
    let day = 25_550;
    for person in 0..2 {
        assert!(shard.admit_person_to_hospital(person, day));
        shard.serious_illness.start(person as u32, day, 30);
    }
    push_route_test_infection(
        &mut shard,
        &program,
        0,
        route_test_bacteria_idx("escherichia_coli"),
        0,
        0,
    );
    shard.seed_infection_context_stocks();
    shard.acute_mortality.observe_non_sepsis(0, 1.0);
    shard.daily_summary.begin_day(true);
    let deaths = shard.progress_mortality(day, 11);
    assert_eq!(deaths.deaths_total, 2);
    assert_eq!(deaths.deaths_background, 1);
    assert_eq!(deaths.deaths_infection_non_sepsis, 1);
    assert_eq!(
        shard.daily_summary.external_counts_mut()[external::SERIOUS_EXCESS],
        0
    );
    for (field, count) in [
        (DailyScalar::InHospitalBeforeMortality, 2),
        (DailyScalar::DeathsInfectionInHospital, 1),
        (DailyScalar::DeathsBackgroundInHospital, 1),
        (
            DailyScalar::DeathsBackgroundInHospitalWithActiveInfection,
            0,
        ),
        (DailyScalar::DeathsWithSeriousUnderlyingIllness, 2),
    ] {
        assert_eq!(
            shard.daily_summary.scalar_for_test(field),
            count,
            "{field:?}"
        );
    }
}

#[test]
fn current_treatment_partition_and_day_five_failure_vector_are_exact() {
    let (mut shard, program) = route_test_shard(4);
    reset_route_test_state(
        &mut shard,
        4,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.treatments.enable_context_tracking();
    let start_day = 100u32;
    let output_day = 105u64;
    // Restart two courses from history, one before its first positive dose.
    for drug in 0..6 {
        shard.treatments.start(0, drug, start_day - 10, 0.0);
        shard.treatments.stop(0, drug).unwrap();
    }
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, 0, start_day, 1.0, TreatmentUseContext::Empiric,),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard
            .treatments
            .start_with_context(0, 1, start_day, 0.0, TreatmentUseContext::Targeted,),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard.treatments.start_with_context(
            1,
            2,
            start_day,
            1.0,
            TreatmentUseContext::OtherNoActiveModelledInfection,
        ),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard
            .treatments
            .start_with_context(2, 3, start_day, 1.0, TreatmentUseContext::Prophylaxis,),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard
            .treatments
            .start_with_context(2, 4, start_day, 1.0, TreatmentUseContext::Empiric,),
        TreatmentStartOutcome::Started
    );

    // A stopped trace stays active. Suspension retains the history only.
    shard.treatments.start(0, 5, start_day, 1.0);
    shard.treatments.stop(0, 5).unwrap();
    shard.treatments.start(3, 0, start_day, 1.0);
    shard.treatments.suspend_person(3);
    assert!(!shard.treatments.current_people().contains(&3));
    for &person in shard.treatments.current_people() {
        let expected = shard
            .treatments
            .records_for_person(person as usize)
            .filter(|exposure| exposure.is_current());
        assert!(shard
            .treatments
            .active_records_for_person(person as usize)
            .filter(|exposure| exposure.is_current())
            .eq(expected));
    }

    let first_bacteria = 0usize;
    let second_bacteria = 1usize;
    push_route_test_infection(&mut shard, &program, 0, first_bacteria, 0, 0);
    let second = push_route_test_infection(&mut shard, &program, 1, second_bacteria, 0, 0);
    // S23 uses strict positive level, not the active-output EPS gate.
    shard.infections[second_bacteria].level[second] = INFECTION_EPS / 2.0;

    shard.daily_summary.begin_day(true);
    shard.finish_current_treatment_outputs(output_day);
    let counts = shard.daily_summary.counts();
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountTargeted as usize],
        1
    );
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountEmpiric as usize],
        1
    );
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountProphylaxis as usize],
        0
    );
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountOther as usize],
        1
    );
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountOtherNoActiveModelledInfection as usize],
        1
    );
    assert_eq!(
        counts
            [DailyScalar::CurrentlyTakingDrugCountOtherActiveAsymptomaticModelledBacterialInfection
                as usize],
        0
    );
    assert_eq!(
        counts[DailyScalar::CurrentlyTakingDrugCountOtherUnknownOrLegacy as usize],
        0
    );
    let failures = shard
        .daily_summary
        .bacteria_counts(DailyBacteriaCount::DrugFailures);
    assert_eq!(failures[first_bacteria], 2);
    assert_eq!(failures[second_bacteria], 1);
    assert_eq!(failures.iter().sum::<u64>(), 3);
}

#[test]
fn b18_post_rule_start_projection_uses_surviving_courses_and_distinct_people() {
    let (mut shard, program) = route_test_shard(4);
    reset_route_test_state(
        &mut shard,
        4,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let day = 100u32;
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);

    assert_eq!(
        shard.treatments.start(0, 0, day, 1.0),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard.treatments.start(0, 1, day, 1.0),
        TreatmentStartOutcome::Started
    );

    assert_eq!(
        shard.treatments.start(1, 0, day, 1.0),
        TreatmentStartOutcome::Started
    );
    assert!(shard.treatments.stop(1, 0).is_some());

    assert_eq!(
        shard.treatments.start(2, 0, day - 1, 1.0),
        TreatmentStartOutcome::Started
    );
    assert_eq!(
        shard.treatments.start(2, 0, day, 1.0),
        TreatmentStartOutcome::Refreshed
    );

    assert_eq!(
        shard.treatments.start(3, 0, day - 1, 1.0),
        TreatmentStartOutcome::Started
    );

    // Person 0 also arrived today. Only person 3 has a treated inpatient day.
    assert!(shard.care_population.admit(0, 100));
    shard.schema6_classification_tags.insert(0, (0, false));
    assert!(shard.care_population.admit(1, 100));
    assert!(shard.care_population.admit(2, 100));
    // Person 2 arrived today and person 3 left. Use their original status.
    shard.schema6_classification_tags.insert(2, (0, false));
    shard.schema6_classification_tags.insert(3, (0, true));
    shard.daily_summary.begin_day(true);
    shard.finish_current_treatment_outputs(u64::from(day));
    // Two new drugs for person 0, a stopped course for 1, a refresh for 2
    // and a continuing course for 3, who began the day in hospital.
    for (field, expected) in [
        (DailyScalar::InpatientAntibioticUsers, 1),
        (DailyScalar::InpatientAntibioticDrugDays, 1),
        (DailyScalar::InpatientMultipleAntibioticUsers, 0),
        (DailyScalar::AntibioticCourseStarts, 2),
    ] {
        assert_eq!(shard.daily_summary.scalar_for_test(field), expected);
    }
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::NewDrugInitiationsCount),
        1,
        "only genuinely new surviving courses contribute, once per person"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::NewDrugInitiationsCountInfected),
        1
    );
    assert_eq!(
        shard
            .treatments
            .records_for_person(2)
            .next()
            .unwrap()
            .current_start_day,
        day - 1
    );
}

#[test]
fn b18_post_rule_infection_intersection_excludes_same_day_down_crossing() {
    let (mut shard, program) = route_test_shard(2);
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let day = 25_550u32;
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let cleared = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let persistent = push_route_test_infection(&mut shard, &program, 1, bacteria, 0, 0);
    shard.seed_infection_context_stocks();
    shard.steady_state_clearance_replacement = false;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.infections[bacteria].baseline_change[cleared] = -1.0;
    shard.infections[bacteria].baseline_change[persistent] = 0.0;
    shard.infections[bacteria].antibiotic_effect[cleared] = 0.0;
    shard.infections[bacteria].antibiotic_effect[persistent] = 0.0;
    shard.infections[bacteria].response_multiplier[cleared] = 1.0;
    shard.infections[bacteria].response_multiplier[persistent] = 1.0;
    for person in 0..2 {
        assert_eq!(
            shard.treatments.start(person, 0, day, 1.0),
            TreatmentStartOutcome::Started
        );
    }

    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(u64::from(day), 0xB18A_0001);
    assert_eq!(shard.active_clinical_infections_by_person, vec![0, 1]);
    shard.finish_current_treatment_outputs(u64::from(day));
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::NewDrugInitiationsCount),
        2
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::NewDrugInitiationsCountInfected),
        1,
        "classification must use the post-D18 infection state"
    );
}

#[test]
fn pre_rule_at_risk_person_days_use_owned_episodes_and_carriage_stocks() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let exchange = Arc::new(DailySummaryExchange::new(
        1,
        DailySummaryLayout::new(program.bacteria_count()),
        false,
        false,
        false,
        true,
        false,
        false,
        program.drug_count(),
        false,
        false,
    ));
    shard.daily_summary_exchange = exchange;
    assert_eq!(shard.alive_people, people);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    for person in [0usize, 1] {
        insert_route_test_microbiome(&mut shard, &program, person, bacteria, 0);
        shard
            .acquisition_population
            .set_microbiome(bacteria, person, true);
    }
    let carrier_record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    // Construction seeds stocks from an already coherent infection/
    // microbiome state. Arrange that state directly: reconciliation is a
    // live transition and would update the same maintained stock before
    // the one-shot seed, counting the fixture twice.
    shard.infections[bacteria].clinical_flags[carrier_record] |= INFECTION_CARRIER;
    push_route_test_infection(&mut shard, &program, 2, bacteria, 0, 0);
    shard.seed_infection_context_stocks();

    shard.daily_summary.begin_day(true);
    shard.capture_pre_rule_at_risk_person_days(0);
    let carrier = shard
        .daily_summary
        .bacteria_counts(DailyBacteriaCount::CarrierAtRiskPersonDays);
    let non_carrier = shard
        .daily_summary
        .bacteria_counts(DailyBacteriaCount::NonCarrierAtRiskPersonDays);
    assert_eq!(carrier[bacteria], 1);
    assert_eq!(non_carrier[bacteria], 1);
}

#[test]
fn schema6_at_risk_excludes_positive_lingering_owners_in_both_carriage_groups() {
    for level in [
        None,
        Some(0.0),
        Some(INFECTION_EPS * 0.5),
        Some(INFECTION_EPS),
        Some(INFECTION_EPS * 2.0),
    ] {
        for carrier in [false, true] {
            let (mut shard, program) = route_test_shard(1);
            reset_route_test_state(
                &mut shard,
                1,
                program.bacteria_count(),
                program.mechanism_count(),
            );
            let bacteria = route_test_bacteria_idx("escherichia_coli");
            if carrier {
                insert_route_test_microbiome(&mut shard, &program, 0, bacteria, 0);
                shard
                    .acquisition_population
                    .set_microbiome(bacteria, 0, true);
            }
            if let Some(level) = level {
                let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
                shard.infections[bacteria].level[record] = level;
            }
            shard.daily_summary.begin_day(true);
            shard.capture_pre_rule_at_risk_person_days(17);
            let owned = u64::from(level.is_some_and(|value| value > 0.0));
            assert_eq!(
                shard
                    .daily_summary
                    .bacteria_counts(DailyBacteriaCount::CarrierAtRiskPersonDays)[bacteria],
                u64::from(carrier) * (1 - owned)
            );
            assert_eq!(
                shard
                    .daily_summary
                    .bacteria_counts(DailyBacteriaCount::NonCarrierAtRiskPersonDays)[bacteria],
                u64::from(!carrier) * (1 - owned)
            );
            assert_eq!(
                shard.schema6_denominator_witness[0].owned_by_bacteria[bacteria],
                owned
            );
        }
    }
}

#[test]
fn schema6_travel_then_death_preserves_output_tag_and_tears_down_live_region() {
    let (mut shard, program) = route_test_shard(2);
    reset_route_test_state(
        &mut shard,
        2,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 2);
    set_route_test_output_regions(&mut shard, &[0, 0], &[0, 2]);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let septic = push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
    push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 0);
    mark_route_test_infection_septic(&mut shard, 0, e_coli, septic);
    shard.daily_summary_exchange = Arc::new(DailySummaryExchange::new(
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
    shard.seed_current_state_stocks();
    shard.seed_infection_context_stocks();
    for person in 0..2 {
        assert_eq!(
            shard.treatments.start(person, person, 25_550, 1.0),
            TreatmentStartOutcome::Started
        );
        shard.current_state_drug_started(person, person, 0);
    }
    shard.daily_summary.begin_day(true);
    shard.schema6_classification_tags.insert(0, (0, false));
    shard.schema6_classification_tags.insert(1, (2, false));
    set_route_test_output_regions(&mut shard, &[0, 0], &[1, 0]);
    for (person, previous, current) in [(0, 0, 1), (1, 2, 0)] {
        current_state::effective_region_changed(
            &shard.daily_summary_exchange,
            0,
            previous,
            current,
            age_at_delta(
                shard.age_days_at_anchor_by_person[person],
                shard.age_delta_at(25_551),
            ),
            false,
            shard.treatments.current_mask(person),
            program.drug_count(),
        );
    }
    shard.kill_person(0, 25_551, DEATH_CAUSE_SEPSIS);
    shard.kill_person(1, 25_551, DEATH_CAUSE_INFECTION_NON_SEPSIS);
    let current = shard.daily_summary_exchange.current_state_live_row(0);
    let layout = crate::engine_v3::daily_summary::DailyCurrentStateSummaryLayout::new(
        program.bacteria_count(),
        program.drug_count(),
    );
    for field in [
        DailyCurrentStateField::LivingByRegionAge,
        DailyCurrentStateField::OnDrugByRegionDrug,
        DailyCurrentStateField::HospitalizedByRegion,
    ] {
        assert!(current[layout.field_range(field)]
            .iter()
            .all(|&value| value == 0));
    }
    let log = publish_daily_summary(&mut shard, 25_551);
    let row = log.row(0).unwrap();
    assert_eq!(row.regional_deaths(0, DailyDeathCause::Sepsis), 1);
    assert_eq!(
        row.regional_deaths(2, DailyDeathCause::InfectionNonSepsis),
        1
    );
    assert_eq!(row.deaths_sepsis_model_scope(), 1);
    assert_eq!(row.deaths_infection_non_sepsis_model_scope(), 1);
    assert_eq!(row.regional_deaths(1, DailyDeathCause::Background), 0);
}

#[test]
fn infection_snapshot_matches_dense_oracle_across_collisions_and_repeated_rows() {
    let people = 86;
    let (mut shard, program) = route_test_shard(people);
    let width = program.drug_count();
    let bacteria_count = program.bacteria_count();
    reset_route_test_state(
        &mut shard,
        people,
        bacteria_count,
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.alive_by_person.fill(1);
    let homes: Vec<_> = (0..people).map(|p| (p % 6) as u8).collect();
    set_route_test_output_regions(&mut shard, &homes, &homes);
    let mut infected = vec![0u64; 6 * bacteria_count];
    let mut positive = vec![0u64; infected.len() * width];
    let mut sums = vec![0u64; positive.len()];
    for bacteria in [0, 1] {
        for (person, &home) in homes.iter().enumerate() {
            let record = push_route_test_infection(&mut shard, &program, person, bacteria, 0, 0);
            let slab = &mut shard.infections[bacteria];
            shard
                .infection_genotypes
                .deactivate(bacteria, slab.profile[record]);
            // Repeats, more IDs than slots, and the same IDs across bacteria.
            let variant = (person / 2) % 19;
            let mut raw = vec![0.0; width];
            if variant != 0 {
                raw[0] = variant as f64 / 19.0;
                raw[bacteria + 1] = (if variant % 2 == 0 { 0.4 } else { 0.5 }) / 65535.0;
                raw[width - 1] = 1.0 - variant as f64 * 1e-7;
            }
            slab.profile[record] = shard.infection_genotypes.activate_profile(bacteria, &raw);
            if person % 3 == 0 {
                slab.clinical_flags[record] |= INFECTION_HOSPITAL_ACQUIRED;
            }
            let cell = home as usize * bacteria_count + bacteria;
            infected[cell] += 1;
            for (drug, value) in raw.into_iter().enumerate() {
                let q = (value * 65535.0).round() as u64;
                positive[cell * width + drug] += u64::from(q != 0);
                sums[cell * width + drug] += q;
            }
        }
    }
    assert!(shard.care_population.admit(3, 25_550));
    shard.set_person_infection_hospitalized(3, true);
    shard
        .regional_resistance_exchange
        .enable_writer(std::io::sink(), 1);
    for epoch in 0..2 {
        shard.capture_post_rule_regional_resistance_snapshot();
        let actual = &shard.infection_summary;
        let expected = &shard.schema6_output_oracle.as_ref().unwrap().infection;
        assert_eq!(actual.sum_q_by_pair, expected.sum_q_by_pair);
        assert_eq!(actual.positive_by_pair, expected.positive_by_pair);
        assert_eq!(
            actual.positive_records_by_bacteria,
            expected.positive_records_by_bacteria
        );
        assert_eq!(
            actual.hospital_acquired_sum_q_by_pair,
            expected.hospital_acquired_sum_q_by_pair
        );
        assert_eq!(
            actual.hospitalized_positive_by_pair,
            expected.hospitalized_positive_by_pair
        );
        assert_eq!(
            actual.hospitalized_sum_q_by_pair,
            expected.hospitalized_sum_q_by_pair
        );
        assert_eq!(actual.mic_lt2_by_pair, expected.mic_lt2_by_pair);
        for (a, b) in actual.mic_sum_by_pair.iter().zip(&expected.mic_sum_by_pair) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
        assert_eq!(actual.context_deltas.is_empty(), epoch != 0);
        // SAFETY: the only shard has finished writing and commit has not begun.
        let slot = unsafe { shard.regional_resistance_exchange.slot_mut(0) };
        assert_eq!(slot.infected, infected.as_slice());
        assert_eq!(slot.positive, positive.as_slice());
        assert_eq!(slot.sum_q, sums.as_slice());
        shard.regional_resistance_exchange.commit(epoch);
    }
    shard
        .regional_resistance_exchange
        .finish()
        .unwrap()
        .unwrap();
}

#[test]
fn schema6_grid_projection_observes_thresholds_without_narrowing_profiles() {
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
    let old = shard.infections[bacteria].profile[record];
    shard.infection_genotypes.deactivate_with_context(
        bacteria,
        old,
        InfectionProfileContext {
            hospital_acquired: false,
            hospitalized: false,
        },
    );
    let mut raw = vec![0.0; program.drug_count()];
    raw[..6].copy_from_slice(&[
        0.0,
        0.4 / 65535.0,
        0.5 / 65535.0,
        0.6 / 65535.0,
        1.0 - 1e-7,
        1.0,
    ]);
    let id = shard.infection_genotypes.activate_profile(bacteria, &raw);
    shard.infections[bacteria].profile[record] = id;
    let flags = shard.infections[bacteria].clinical_flags[record];
    shard.capture_post_rule_regional_resistance_snapshot();
    let base = bacteria * program.drug_count();
    for (drug, expected_q) in [0u64, 0, 1, 1, 65535, 65535].into_iter().enumerate() {
        assert_eq!(
            shard.infection_summary.sum_q_by_pair[base + drug],
            expected_q
        );
        assert_eq!(
            shard.infection_summary.positive_by_pair[base + drug],
            u64::from(expected_q != 0)
        );
        let p = program.pair_potency()[base + drug];
        let r = expected_q as f64 / 65535.0;
        let mic = if p > 1e-9 {
            1.0 / ((1.0 - r).clamp(1e-6, 1.0) * p)
        } else {
            1e12
        };
        assert_eq!(
            shard.infection_summary.mic_sum_by_pair[base + drug].to_bits(),
            mic.to_bits()
        );
        assert_eq!(
            shard.infection_summary.mic_lt2_by_pair[base + drug],
            u64::from(p > 0.5 && r < 1.0 - 0.5 / p)
        );
    }
    assert_eq!(
        shard.infection_genotypes.profile(bacteria, id),
        raw.as_slice()
    );
    assert_eq!(shard.infections[bacteria].clinical_flags[record], flags);
}

#[test]
fn diagnostic_first_targeted_start_uses_the_panel_at_selection() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());
    for (name, ready) in [("escherichia_coli", false), ("staphylococcus_aureus", true)] {
        let b = route_test_bacteria_idx(name);
        let i = push_route_test_infection(&mut shard, &program, 0, b, 0, 0);
        shard.infections[b].diagnostic_slot[i] = shard.diagnostics.allocate();
        for (outcome, panel_available) in [
            (TreatmentStartOutcome::Refreshed, !ready),
            (TreatmentStartOutcome::Started, ready),
            (TreatmentStartOutcome::Started, !ready),
        ] {
            let flags = &mut shard.infections[b].clinical_flags[i];
            if panel_available {
                *flags |= INFECTION_RESISTANCE_RESULT_READY;
            } else {
                *flags &= !INFECTION_RESISTANCE_RESULT_READY;
            }
            shard.record_schema6_targeted_start(0, TreatmentUseContext::Targeted, outcome, 1 << b);
        }
        let diagnosis = shard.infections[b].course[i].observed.diagnosis;
        assert_eq!(diagnosis.first_targeted_with_result, Some(ready));
    }
}

#[test]
fn schema6_targeted_start_survives_unretained_day_and_fade_but_not_reselection() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    let slot = shard.diagnostics.allocate();
    shard.infections[bacteria].diagnostic_slot[record] = slot;
    let mut tracker = ClinicalEpisodeOutputTracker::default();
    tracker.observe_diagnostic(
        10, true, 0, bacteria, false, true, true, false, false, false, true,
    );
    shard.clinical_episode_outputs = Some(tracker);
    shard.daily_summary.begin_day(false);
    shard.record_schema6_targeted_start(
        0,
        TreatmentUseContext::Targeted,
        TreatmentStartOutcome::Refreshed,
        1u64 << bacteria,
    );
    assert!(shard.schema6_targeted_starts.is_empty());
    shard.record_schema6_targeted_start(
        0,
        TreatmentUseContext::Targeted,
        TreatmentStartOutcome::Started,
        0,
    );
    assert_eq!(
        shard.schema6_targeted_starts.get(&0).copied().unwrap_or(0),
        0
    );
    shard.record_schema6_targeted_start(
        0,
        TreatmentUseContext::Targeted,
        TreatmentStartOutcome::Started,
        1u64 << bacteria,
    );
    shard.infections[bacteria].level[record] = INFECTION_EPS * 0.5;
    let event = shard.schema6_targeted_starts[&0] & (1u64 << bacteria) != 0;
    let mut tracker = shard.clinical_episode_outputs.take().unwrap();
    tracker.observe_diagnostic(
        11, false, 0, bacteria, false, false, false, false, event, false, false,
    );
    let report = tracker.finish_horizon();
    let starts = report
        .patches
        .iter()
        .filter(|patch| patch.field == DailyClinicalEpisodeCount::DiagnosticTargetedTreatment)
        .collect::<Vec<_>>();
    assert_eq!(starts.len(), 1);
    assert_eq!(starts[0].epoch, 10);
}

#[test]
fn schema6_ast_ready_on_fading_day_is_retained_but_physical_retirement_is_not() {
    for target in [INFECTION_EPS * 0.5, 0.0] {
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
        let slot = shard.diagnostics.allocate();
        shard.infections[bacteria].diagnostic_slot[record] = slot;
        shard.identified_infections_by_person[0] = 1;
        shard.identified_records_by_bacteria[bacteria] = 1;
        shard.daily_summary_exchange.increment_testing_stock(
            0,
            DailyTestingField::IdentifiedInfections,
            bacteria,
        );
        let sample = shard.infections[bacteria].profile[record];
        shard.infection_genotypes.retain_profile(bacteria, sample);
        shard.diagnostics.order_ast(slot, 25_550, sample);
        let mut day = 25_550u64;
        while !shard.testing_program.result_due(25_550, day) {
            day += 1;
        }
        assert!(shard.testing_program.daily_rates(day).resistance_available);
        let mut tracker = ClinicalEpisodeOutputTracker::default();
        tracker.observe_diagnostic(
            (day - 1) as u32,
            true,
            0,
            bacteria,
            false,
            true,
            true,
            false,
            false,
            false,
            true,
        );
        shard.clinical_episode_outputs = Some(tracker);
        shard.immune_clearance = false;
        shard.steady_state_clearance_replacement = false;
        shard.clinical_progression = false;
        shard.seed_infection_context_stocks();
        shard.infections[bacteria].baseline_change[record] =
            target - shard.infections[bacteria].level[record];
        shard.infections[bacteria].antibiotic_effect[record] = 0.0;
        shard.daily_summary.begin_day(true);
        let progress = shard.progress_infections(day, 0xA57_5EED);
        assert_eq!(progress.resistance_results, 1);
        let report = shard
            .clinical_episode_outputs
            .take()
            .unwrap()
            .finish_horizon();
        let completed = report
            .patches
            .iter()
            .filter(|patch| patch.field == DailyClinicalEpisodeCount::DiagnosticResistanceTesting)
            .map(|patch| patch.count)
            .sum::<u64>();
        assert_eq!(completed, u64::from(target > 0.0));
        assert_eq!(
            shard.person_infections.find_bacteria(0, bacteria).is_some(),
            target > 0.0
        );
    }
}

#[test]
#[ignore = "bounded schema-6 operator-owned CSV, D01 and nonperturbation evidence"]
fn schema6_bounded_output_and_model_state_evidence() {
    use sha2::{Digest, Sha256};
    use std::io::{BufReader, Write as _};
    let root = std::path::PathBuf::from(
        std::env::var_os("AMR_SCHEMA6_EVIDENCE_ROOT")
            .expect("operator must provide a new bounded evidence directory"),
    );
    std::fs::create_dir(&root).expect("evidence directory must be create-new");
    let source_commit = std::env::var("AMR_SCHEMA6_SOURCE_COMMIT")
        .expect("exact compiled source commit is required");
    let binary_sha256 = format!(
        "{:x}",
        Sha256::digest(std::fs::read(std::env::current_exe().unwrap()).unwrap())
    );
    if std::env::var_os("AMR_SEPSIS_ISOLATED_ONLY").is_some() {
        sepsis_timing_isolated_stock_evidence(&root.join("isolated-stock"));
        return;
    }
    let cases = [
        (
            "modern-one",
            2_000usize,
            730usize,
            33_580u64,
            1usize,
            0xC5A6_2026_1018,
        ),
        ("modern-two", 2_000, 730, 33_580, 2, 0xC5A6_2026_1018),
        ("natural", 1_000, 16, 0, 1, 0xC5A6_2026_1018),
        ("seeded-two", 2_000, 730, 33_580, 2, 0x5E95_2026_1019),
    ];
    for (name, people, passes, epoch, workers, seed) in cases {
        let config = matched_baseline_runtime_config(people, workers, seed);
        let run = GenotypeEpochRunConfig {
            passes,
            epoch_start: epoch,
            seed,
            calibration_collect_stride: 1,
            clearance_prefetch_distance: 128,
        };
        let mut previous_csv = None;
        for repeat in 0..1 {
            let label = format!("{name}-{repeat}");
            let regional_path = root.join(format!("{label}.regional.csv"));
            let csv_path = root.join(format!("{label}.csv"));
            let mut observed = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
                config.clone(),
                crate::config::matched_baseline_inputs(),
            );
            observed.enable_regional_resistance_output(
                File::options()
                    .write(true)
                    .create_new(true)
                    .open(&regional_path)
                    .unwrap(),
                42,
            );
            let report = observed.run(run);
            let regional = observed
                .finish_regional_resistance_output()
                .unwrap()
                .expect("mandatory observed source");
            let mut control = GenotypeEpochRuntime::new_with_matched_baseline_inputs(
                config.clone(),
                crate::config::matched_baseline_inputs(),
            );
            let control_report = control.run(GenotypeEpochRunConfig {
                calibration_collect_stride: 0,
                ..run
            });
            assert_eq!(report.completed_passes, control_report.completed_passes);
            assert_eq!(report.alive_people, control_report.alive_people);
            assert_eq!(report.unborn_people, control_report.unborn_people);
            assert_eq!(report.deaths_total, control_report.deaths_total);
            let mut state_digests = Vec::new();
            for (observed, control) in report.workers.iter().zip(&control_report.workers) {
                assert_eq!(
                    observed.schema6_model_state_sha256, control.schema6_model_state_sha256,
                    "output collection perturbed actual model state for {label}"
                );
                state_digests.push(observed.schema6_model_state_sha256.clone());
                assert_eq!(
                    observed.sepsis_fading_crossings,
                    control.sepsis_fading_crossings
                );
                assert_eq!(
                    observed.sepsis_testing_observations,
                    control.sepsis_testing_observations
                );
            }
            let mut crossings = File::options()
                .write(true)
                .create_new(true)
                .open(root.join(format!("{label}.septic-fading.jsonl")))
                .unwrap();
            let mut testing = File::options()
                .write(true)
                .create_new(true)
                .open(root.join(format!("{label}.testing-context.jsonl")))
                .unwrap();
            for worker in &report.workers {
                for &(step, person, bacteria, before, after) in &worker.sepsis_fading_crossings {
                    writeln!(crossings, "{{\"step\":{step},\"person\":{person},\"bacteria\":{bacteria},\"before\":{before:?},\"after\":{after:?}}}").unwrap();
                }
                for &(step, person, bacteria, ast, septic, probability) in
                    &worker.sepsis_testing_observations
                {
                    writeln!(testing, "{{\"step\":{step},\"person\":{person},\"bacteria\":{bacteria},\"ast\":{ast},\"septic\":{septic},\"probability\":{probability:?}}}").unwrap();
                }
            }
            crossings.sync_all().unwrap();
            testing.sync_all().unwrap();
            let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
                crate::engine_v3::full_output::V3FullOutputIdentity::baseline(42).unwrap(),
                (&report).into(),
            )
            .unwrap();
            artifact
                .validate_coverage(
                    crate::engine_v3::full_output::V3FullOutputCoverageExpectation::new(
                        passes,
                        epoch,
                        1,
                        people as u64,
                    )
                    .unwrap(),
                )
                .unwrap();
            let file = File::options()
                .write(true)
                .create_new(true)
                .open(&csv_path)
                .unwrap();
            let attestation = artifact
                .write_compatible_csv(
                    file,
                    BufReader::new(File::open(&regional_path).unwrap()),
                    &regional,
                )
                .unwrap();
            if let Some(previous) = previous_csv.as_ref() {
                assert_eq!(
                    &attestation.sha256, previous,
                    "same-input Full CSV must repeat byte-for-byte"
                );
            }
            previous_csv = Some(attestation.sha256.clone());
            let mut combined = BTreeMap::<u64, Schema6DenominatorWitness>::new();
            for worker in &report.workers {
                for row in &worker.schema6_denominator_witness {
                    let entry = combined.entry(row.time_step).or_insert_with(|| {
                        Schema6DenominatorWitness {
                            time_step: row.time_step,
                            living_start: 0,
                            owned_by_bacteria: vec![0; 42],
                            carriers_start_by_bacteria: vec![0; 42],
                            owned_carriers_by_bacteria: vec![0; 42],
                        }
                    });
                    entry.living_start += row.living_start;
                    for bacteria in 0..42 {
                        entry.owned_by_bacteria[bacteria] += row.owned_by_bacteria[bacteria];
                        entry.carriers_start_by_bacteria[bacteria] +=
                            row.carriers_start_by_bacteria[bacteria];
                        entry.owned_carriers_by_bacteria[bacteria] +=
                            row.owned_carriers_by_bacteria[bacteria];
                    }
                }
            }
            assert_eq!(combined.len(), passes);
            let bacteria = crate::simulation::population::BACTERIA_LIST
                .iter()
                .map(|name| name.replace(' ', "_"))
                .collect::<Vec<_>>();
            let mut witness = File::options()
                .write(true)
                .create_new(true)
                .open(root.join(format!("{label}.d01.json")))
                .unwrap();
            write!(witness, "{{\"schema\":\"amr.csv-d01-denominator-witness.v1\",\"candidate_commit\":\"{source_commit}\",\"binary_sha256\":\"{binary_sha256}\",\"csv_sha256\":\"{}\",\"bacteria_names\":{:?},\"rows\":[", attestation.sha256, bacteria).unwrap();
            for (index, row) in combined.values().enumerate() {
                if index != 0 {
                    write!(witness, ",").unwrap();
                }
                write!(witness, "{{\"time_step\":{},\"living_start\":{},\"owned_by_bacteria\":{:?},\"carriers_start_by_bacteria\":{:?},\"owned_carriers_by_bacteria\":{:?}}}", row.time_step, row.living_start, row.owned_by_bacteria, row.carriers_start_by_bacteria, row.owned_carriers_by_bacteria).unwrap();
            }
            writeln!(witness, "]}}").unwrap();
            witness.sync_all().unwrap();
            let mut receipt = File::options()
                .write(true)
                .create_new(true)
                .open(root.join(format!("{label}.receipt.json")))
                .unwrap();
            writeln!(receipt, "{{\"source_commit\":\"{source_commit}\",\"test_binary_sha256\":\"{binary_sha256}\",\"csv_sha256\":\"{}\",\"rows\":{passes},\"columns\":{},\"population\":{people},\"workers\":{workers},\"actual_model_state_equal\":true,\"state_sha256_by_worker\":{:?}}}", attestation.sha256, attestation.columns, state_digests).unwrap();
            println!("AMR_SCHEMA6_BOUNDED case={label} status=pass rows={passes} columns={} csv_sha256={}", attestation.columns, attestation.sha256);
        }
    }
    sepsis_timing_isolated_stock_evidence(&root.join("isolated-stock"));
}

// Also inserted verbatim in a separately identified baseline test-only
// overlay. No production flag selects old/new timing: the same fixture
// executes each actual implementation's progression and CSV writer.
fn sepsis_timing_isolated_stock_evidence(root: &std::path::Path) {
    use std::io::BufReader;
    std::fs::create_dir(root).unwrap();
    let (mut shard, program) = route_test_shard_tracked_current_state(1);
    shard.summary_exchange.prepare_log(3);
    shard.daily_summary_exchange.prepare_log(3);
    shard.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = push_route_test_infection(&mut shard, &program, 0, bacteria, 0, 0);
    mark_route_test_infection_septic(&mut shard, 0, bacteria, record);
    shard.infections[bacteria].level[record] = INFECTION_EPS * 2.0;
    shard.infections[bacteria].baseline_change[record] = 0.0;
    shard.infections[bacteria].antibiotic_effect[record] = 0.0;
    shard.infections[bacteria].response_multiplier[record] = 1.0;
    shard.immune_clearance = false;
    shard.steady_state_clearance_replacement = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.hospitalization = false;
    shard.seed_infection_context_stocks();
    let regional_path = root.join("regional.csv");
    shard.regional_resistance_exchange.enable(
        File::options()
            .write(true)
            .create_new(true)
            .open(&regional_path)
            .unwrap(),
        42,
    );
    let mut actual_crossing = None;
    for day in 33_579..=33_581 {
        shard.daily_summary.begin_day(true);
        shard.capture_pre_rule_at_risk_person_days(day);
        shard.capture_pre_rule_calibration_snapshot();
        shard.progress_sepsis_onset(day, 0x5E95_1501);
        if day == 33_580 {
            assert!(shard.infections[bacteria].level[record] > INFECTION_EPS);
            shard.infections[bacteria].baseline_change[record] =
                INFECTION_EPS * 0.5 - shard.infections[bacteria].level[record];
        } else {
            shard.infections[bacteria].baseline_change[record] = 0.0;
        }
        shard.progress_infections(day, 0x5E95_1501);
        if day == 33_580 {
            let level = shard.infections[bacteria].level[record];
            assert!(level > 0.0 && level <= INFECTION_EPS);
            actual_crossing = Some(day);
        }
        shard.capture_post_rule_regional_resistance_snapshot();
        shard.finish_daily_summary(day);
        shard.daily_summary_exchange.publish(
            0,
            day,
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
        shard.publish_schema6_classification_corrections(day);
        shard
            .summary_exchange
            .publish(0, &shard.infection_summary, &shard.microbiome_summary);
        shard.summary_exchange.reduce(0);
        shard.daily_summary_exchange.reduce(0);
        shard.summary_exchange.commit(day);
        shard.daily_summary_exchange.commit(day);
        shard.regional_resistance_exchange.commit(day);
    }
    let daily = shard.daily_summary_exchange.take_log();
    let activity = shard.daily_summary_exchange.take_activity_log();
    let testing = shard.daily_summary_exchange.take_testing_log();
    let infection_context = shard.daily_summary_exchange.take_infection_context_log();
    let current_state = shard.daily_summary_exchange.take_current_state_log();
    let resistance = shard.summary_exchange.take_log();
    let genotype_detail = shard.summary_exchange.take_genotype_detail_log();
    let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(42).unwrap(),
        crate::engine_v3::full_output::V3FullOutputSources {
            daily: &daily,
            activity: &activity,
            testing: &testing,
            infection_context: &infection_context,
            current_state: &current_state,
            resistance: &resistance,
            genotype_detail: &genotype_detail,
        },
    )
    .unwrap();
    let regional = shard
        .regional_resistance_exchange
        .finish()
        .unwrap()
        .unwrap();
    let csv = File::options()
        .write(true)
        .create_new(true)
        .open(root.join("output.csv"))
        .unwrap();
    artifact
        .write_compatible_csv(
            csv,
            BufReader::new(File::open(regional_path).unwrap()),
            &regional,
        )
        .unwrap();
    assert_eq!(actual_crossing, Some(33_580));
    std::fs::write(
        root.join("actual-crossing-step.txt"),
        format!("{}\n", actual_crossing.unwrap()),
    )
    .unwrap();
}

#[test]
fn production_progression_emits_resolutions_and_long_duration_without_deaths_or_h_pylori() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    let e_coli = route_test_bacteria_idx("escherichia_coli");
    let h_pylori = route_test_bacteria_idx("helicobacter_pylori");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let resolving = push_route_test_infection(&mut shard, &program, 0, e_coli, 0, 0);
    // Eligible day 80 inverts to infection-start day 79, so day 101 has
    // strict duration 22 and qualifies for both B09 thresholds.
    push_route_test_infection(&mut shard, &program, 1, e_coli, 0, 80);
    // H. pylori remains physically active but is outside B09 scope.
    push_route_test_infection(&mut shard, &program, 2, h_pylori, 0, 0);
    // This record is retired by death before D18 and must not become S21.
    push_route_test_infection(&mut shard, &program, 3, klebsiella, 0, 0);
    shard.infections[e_coli].baseline_change[resolving] = -1.0;
    shard.immune_clearance = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.seed_infection_context_stocks();

    let day = 101u64;
    shard.daily_summary.begin_day(true);
    shard.kill_person(3, day, DEATH_CAUSE_BACKGROUND);
    // The direct death mutation invalidates the treatment activity
    // snapshot. Cross the same phase boundary as the production epoch
    // loop before D18 reads treatment activity.
    shard.treatments.rebuild_activity_snapshot();
    shard.progress_infections(day, 0xB09A_5A21);
    shard.daily_summary.finish_long_infection_people();

    let counts = shard.daily_summary.counts();
    let resolutions = shard
        .daily_summary
        .bacteria_counts(DailyBacteriaCount::InfectionResolutions);
    assert_eq!(resolutions[e_coli], 1);
    assert_eq!(resolutions[klebsiella], 0);
    assert_eq!(resolutions.iter().sum::<u64>(), 1);
    assert_eq!(counts[DailyScalar::Infected10DaysCount as usize], 1);
    assert_eq!(counts[DailyScalar::Infected21DaysCount as usize], 1);
}

#[test]
fn treatment_admission_schedules_first_eligible_discharge_after_admission_day() {
    let people = 1usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.discharge_blocking_drugs_by_person.fill(0);
    shard.care_dirty_by_person.fill(0);
    shard.care_dirty_people.clear();

    let admission_day = 25_550u64;
    let seed = 0xA11D_15C4_A263_0001u64;
    assert!(shard.admit_person_to_hospital(0, admission_day));
    assert_eq!(
        shard.care_dirty_people,
        vec![0],
        "the shared treatment-admission path must request discharge scheduling"
    );
    shard.synchronize_care_contexts(admission_day, seed);

    let mut due = Vec::new();
    shard
        .care_population
        .take_due_discharges(admission_day, &mut due);
    assert!(due.is_empty(), "v1 gives no same-day discharge trial");
    shard
        .care_population
        .take_due_discharges(u32::MAX as u64, &mut due);
    assert_eq!(
        due,
        vec![0],
        "an eligible OPAT-style admission must receive a finite discharge event"
    );
}

// These tests condition on a successful candidate, then independently
// check placement. Find a draw satisfying both the current initiation
// probability and the requested side of the OPAT threshold.
fn admission_test_seed(probe: &GenotypeShard, day: u64, expected_admit: bool) -> u64 {
    let masks = probe.treatment_program.available_drug_masks(day);
    let mut candidates = Vec::new();
    (0u64..4_096)
        .find(|&seed| {
            probe.treatment_initiation_index.generate_candidates(
                &probe.treatment_program,
                day,
                seed ^ 0xA54F_F53A_5F1D_36F1,
                &masks,
                &mut candidates,
            );
            if !candidates.contains(&0) {
                return false;
            }
            let choice_draw = splitmix64(
                seed ^ day.wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (probe.global_start as u64).wrapping_mul(0xA076_1D64_78BD_642F)
                    ^ 0x4528_21E6_38D0_1377,
            );
            let draw = splitmix64(choice_draw ^ 0xBE54_66CF_34E9_0C6C);
            (unit_f64(draw) < 0.70) == expected_admit
        })
        .unwrap()
}

#[test]
fn treatment_admission_is_trigger_invariant_after_success() {
    let day = 25_550u64;
    // Fixed contract fixtures: expected classes are not derived from the
    // predicates under test.
    let hospital_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "meropenem")
        .unwrap();
    let opat_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "ceftriaxone")
        .unwrap();
    let ordinary_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "amoxicillin")
        .unwrap();
    let forced_draw = |expected_admit: bool| {
        (0u64..4_096)
            .find(|&response_draw| {
                let draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
                (unit_f64(draw) < 0.70) == expected_admit
            })
            .unwrap()
    };

    for (drug, expected, label) in [
        (hospital_drug, true, "hospital-managed"),
        (opat_drug, true, "OPAT-positive"),
        (opat_drug, false, "OPAT-negative"),
        (ordinary_drug, false, "ordinary"),
    ] {
        let (mut routine, program) = route_test_shard(1);
        reset_route_test_state(
            &mut routine,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(&mut routine, 1);
        let bacteria = route_test_bacteria_idx("escherichia_coli");
        let record =
            push_route_test_infection_with_syndrome(&mut routine, &program, 0, bacteria, 0, 1, 0);
        routine.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
        increment_person_count(
            &mut routine.symptomatic_infections_by_person[0],
            &mut routine.symptomatic_people,
        );
        routine.symptomatic_records_by_bacteria[bacteria] += 1;
        routine.routine_drug_override_for_test = Some(drug);
        routine.mark_treatment_context_dirty(0);
        routine.synchronize_treatment_contexts();
        let seed = admission_test_seed(&routine, day, expected);
        let (_, initiation, _) =
            routine.progress_treatment_observation_actions_and_toxicity(day, seed);
        assert_eq!(initiation.3, 1, "{label} routine action");
        assert_eq!(
            routine.care_population.is_hospitalized(0),
            expected,
            "{label} routine"
        );
    }

    for trigger in [
        TreatmentSelectionTrigger::TreatmentFailure,
        TreatmentSelectionTrigger::Restart {
            preferred_drug: None,
        },
    ] {
        for (drug, response_draw, expected, label) in [
            (hospital_drug, 0xAD01_1001, true, "hospital-managed"),
            (opat_drug, forced_draw(true), true, "OPAT-positive"),
            (opat_drug, forced_draw(false), false, "OPAT-negative"),
            (ordinary_drug, 0xAD01_1002, false, "ordinary"),
        ] {
            let (mut forced, program) = route_test_shard(1);
            reset_route_test_state(
                &mut forced,
                1,
                program.bacteria_count(),
                program.mechanism_count(),
            );
            reset_route_test_care(&mut forced, 1);
            let bacteria = route_test_bacteria_idx("escherichia_coli");
            let record = push_route_test_infection_with_syndrome(
                &mut forced,
                &program,
                0,
                bacteria,
                0,
                1,
                0,
            );
            let mut context = forced.treatment_selection_context(0, day);
            context.selection_trigger = trigger;
            let admission_draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
            assert!(forced.start_drug_for_tracked_infection(
                0,
                1u64 << bacteria,
                drug,
                day,
                response_draw,
                admission_draw,
                context,
            ));
            assert_eq!(
                forced.care_population.is_hospitalized(0),
                expected,
                "{label} {trigger:?}"
            );
            assert_eq!(
                forced.discharge_blocking_drugs_by_person[0],
                u8::from(label == "hospital-managed")
            );
            assert_eq!(forced.infections[bacteria].days_on_treatment[record], 0);
        }
    }
}

#[test]
fn continuing_a_course_does_not_repeat_the_admission_trial() {
    let day = 25_550u64;
    let hospital_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "meropenem")
        .unwrap();
    let opat_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "ceftriaxone")
        .unwrap();
    for (drug, expected_admit, label) in [
        (hospital_drug, true, "hospital-managed"),
        (opat_drug, true, "OPAT-positive"),
        (opat_drug, false, "OPAT-negative"),
    ] {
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
        assert_eq!(
            shard.treatments.start_with_context(
                0,
                drug,
                (day - 1) as u32,
                1.0,
                TreatmentUseContext::Empiric,
            ),
            TreatmentStartOutcome::Started,
        );
        shard.routine_drug_override_for_test = Some(drug);
        shard.mark_treatment_context_dirty(0);
        shard.synchronize_treatment_contexts();
        let seed = admission_test_seed(&shard, day, expected_admit);
        let (_, initiation, _) =
            shard.progress_treatment_observation_actions_and_toxicity(day, seed);
        assert_eq!(initiation.3, 0, "{label} refresh action");
        assert_eq!(
            shard.routine_start_outcome_for_test,
            Some(TreatmentStartOutcome::Refreshed),
        );
        assert_eq!(
            shard.treatment_admission_trials_for_test, 0,
            "{label} no new trial"
        );
        assert_eq!(shard.care_population.is_hospitalized(0), false, "{label}");
    }

    let (mut inpatient, program) = route_test_shard(1);
    reset_route_test_state(
        &mut inpatient,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut inpatient, 1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record =
        push_route_test_infection_with_syndrome(&mut inpatient, &program, 0, bacteria, 0, 1, 0);
    inpatient.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut inpatient.symptomatic_infections_by_person[0],
        &mut inpatient.symptomatic_people,
    );
    inpatient.symptomatic_records_by_bacteria[bacteria] += 1;
    assert_eq!(
        inpatient.treatments.start_with_context(
            0,
            opat_drug,
            (day - 1) as u32,
            1.0,
            TreatmentUseContext::Empiric,
        ),
        TreatmentStartOutcome::Started,
    );
    assert!(inpatient.admit_person_to_hospital(0, day - 10));
    let admission_day = inpatient.care_population.admission_day_for_test(0);
    inpatient.routine_drug_override_for_test = Some(opat_drug);
    inpatient.mark_treatment_context_dirty(0);
    inpatient.synchronize_treatment_contexts();
    let seed = admission_test_seed(&inpatient, day, true);
    let (_, initiation, _) =
        inpatient.progress_treatment_observation_actions_and_toxicity(day, seed);
    assert_eq!(initiation.3, 0);
    assert_eq!(
        inpatient.routine_start_outcome_for_test,
        Some(TreatmentStartOutcome::Refreshed),
    );
    assert_eq!(inpatient.treatment_admission_trials_for_test, 0);
    assert_eq!(
        inpatient.care_population.admission_day_for_test(0),
        admission_day
    );
}

#[test]
fn forced_production_actions_reach_the_shared_admission_rule() {
    let day = 25_550u64;
    let hospital_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "meropenem")
        .unwrap();
    let old_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "amoxicillin")
        .unwrap();
    let bacteria = route_test_bacteria_idx("escherichia_coli");

    let (mut failure, program) = route_test_shard(1);
    reset_route_test_state(
        &mut failure,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut failure, 1);
    let record =
        push_route_test_infection_with_syndrome(&mut failure, &program, 0, bacteria, 0, 1, 0);
    failure.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut failure.symptomatic_infections_by_person[0],
        &mut failure.symptomatic_people,
    );
    failure.symptomatic_records_by_bacteria[bacteria] += 1;
    failure.treatments.start_with_context(
        0,
        old_drug,
        (day - 4) as u32,
        1.0,
        TreatmentUseContext::Empiric,
    );
    failure.infections[bacteria].link_course(record, old_drug, 1.0);
    failure
        .treatment_failure_history
        .record_failure(0, bacteria, day as i32);
    failure.forced_drug_override_for_test = Some(hospital_drug);
    let seed = (0u64..4_096)
        .find(|&seed| {
            let draw = failure.treatment_failure_event_draw(bacteria, 0, day, seed);
            !failure.treatment_program.no_second_line(bacteria, draw)
        })
        .unwrap();
    let (started, abandoned) =
        failure.process_treatment_failure(bacteria, 1 << bacteria, 0, day, seed);
    assert!(started && !abandoned);
    assert!(failure.care_population.is_hospitalized(0));

    let (mut restart, restart_program) = route_test_shard(1);
    reset_route_test_state(
        &mut restart,
        1,
        restart_program.bacteria_count(),
        restart_program.mechanism_count(),
    );
    reset_route_test_care(&mut restart, 1);
    let record = push_route_test_infection_with_syndrome(
        &mut restart,
        &restart_program,
        0,
        bacteria,
        0,
        1,
        0,
    );
    restart.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
    increment_person_count(
        &mut restart.symptomatic_infections_by_person[0],
        &mut restart.symptomatic_people,
    );
    restart.symptomatic_records_by_bacteria[bacteria] += 1;
    restart.infections[bacteria].mark_restart_tracking(record, day - 1, old_drug);
    // `process_treatment_restart` consumes a return already selected by
    // the opening observation stage.
    restart.infections[bacteria].restart_window_assessed[record] = 1;
    restart.forced_drug_override_for_test = Some(hospital_drug);
    assert!(restart.process_treatment_restart(bacteria, record, 0, day, 0xAD01_2001));
    assert!(restart.care_population.is_hospitalized(0));
}

#[test]
fn treatment_admission_requires_success_and_preserves_inpatient_state() {
    let day = 25_550u64;
    let hospital_drug = DRUG_SHORT_NAMES
        .iter()
        .position(|&d| d == "meropenem")
        .unwrap();
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    assert!(shard.admit_person_to_hospital(0, day - 10));
    let admission_day = shard.care_population.admission_day_for_test(0);
    assert!(!shard.apply_treatment_triggered_admission(0, hospital_drug, day, 0));
    assert_eq!(
        shard.care_population.admission_day_for_test(0),
        admission_day
    );

    let (mut disabled, disabled_program) = route_test_shard(1);
    reset_route_test_state(
        &mut disabled,
        1,
        disabled_program.bacteria_count(),
        disabled_program.mechanism_count(),
    );
    reset_route_test_care(&mut disabled, 1);
    disabled.hospitalization = false;
    assert!(!disabled.apply_treatment_triggered_admission(0, hospital_drug, day, 0));
    assert!(!disabled.care_population.is_hospitalized(0));

    let (mut full, full_program) = route_test_shard(1);
    reset_route_test_state(
        &mut full,
        1,
        full_program.bacteria_count(),
        full_program.mechanism_count(),
    );
    reset_route_test_care(&mut full, 1);
    for name in ["amoxicillin", "azithromycin", "doxycycline"] {
        let drug = DRUG_SHORT_NAMES.iter().position(|&d| d == name).unwrap();
        assert_eq!(
            full.treatments.start_with_context(
                0,
                drug,
                (day - 1) as u32,
                1.0,
                TreatmentUseContext::Empiric
            ),
            TreatmentStartOutcome::Started,
        );
    }
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    push_route_test_infection_with_syndrome(&mut full, &full_program, 0, bacteria, 0, 1, 0);
    let context = full.treatment_selection_context(0, day);
    let response_draw = 0xAD01_CAFE;
    let admission_draw = splitmix64(response_draw ^ 0xBE54_66CF_34E9_0C6C);
    assert!(!full.start_drug_for_tracked_infection(
        0,
        1u64 << bacteria,
        hospital_drug,
        day,
        response_draw,
        admission_draw,
        context,
    ));
    assert!(!full.care_population.is_hospitalized(0));
}

fn configure_sepsis_onset_region_fixture(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    home_region: Region,
    current_region: Region,
) {
    reset_route_test_state(
        shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(shard, 1);
    shard.region_living_by_person[0] = home_region as u8;
    let age_days = shard.age_days_at_anchor_by_person[0];
    let disruption = shard.acquisition_population.disruption(0);
    shard.acquisition_population.update_context_and_disruption(
        0,
        AcquisitionPersonContext::from_person_values(
            current_region as u8,
            home_region as u8,
            age_days,
            false,
        ),
        disruption,
        &shard.acquisition_envelopes,
    );
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    push_route_test_infection(shard, program, 0, bacteria, 0, 0);
}

#[test]
fn sepsis_onset_uses_home_region_not_current_travel_region() {
    let (mut europe_trip, program) = route_test_shard(1);
    let (mut africa_trip, _) = route_test_shard(1);
    let (mut africa_home, _) = route_test_shard(1);
    configure_sepsis_onset_region_fixture(
        &mut europe_trip,
        &program,
        Region::NorthAmerica,
        Region::Europe,
    );
    configure_sepsis_onset_region_fixture(
        &mut africa_trip,
        &program,
        Region::NorthAmerica,
        Region::Africa,
    );
    configure_sepsis_onset_region_fixture(
        &mut africa_home,
        &program,
        Region::Africa,
        Region::Europe,
    );

    let timestep = 25_552;
    let seed = 0x5E95_1500;
    let europe_trip_result = europe_trip.progress_sepsis_onset(timestep, seed);
    let africa_trip_result = africa_trip.progress_sepsis_onset(timestep, seed);
    let africa_home_result = africa_home.progress_sepsis_onset(timestep, seed);
    assert_eq!(europe_trip_result.0, 1);
    assert_eq!(africa_trip_result.0, 1);
    assert_eq!(africa_home_result.0, 1);
    assert_eq!(
        europe_trip_result, africa_trip_result,
        "changing only the travel region must not change sepsis onset"
    );
    assert_ne!(
        europe_trip_result.2, africa_home_result.2,
        "changing the home region must change the onset probability witness"
    );
}

#[test]
fn sepsis_recovery_uses_home_region_not_current_travel_region() {
    let (mut europe_trip, program) = route_test_shard(1);
    let (mut africa_trip, _) = route_test_shard(1);
    let (mut africa_home, _) = route_test_shard(1);
    configure_sepsis_recovery_region_fixture(
        &mut europe_trip,
        &program,
        Region::NorthAmerica,
        Region::Europe,
    );
    configure_sepsis_recovery_region_fixture(
        &mut africa_trip,
        &program,
        Region::NorthAmerica,
        Region::Africa,
    );
    configure_sepsis_recovery_region_fixture(
        &mut africa_home,
        &program,
        Region::Africa,
        Region::Europe,
    );

    let timestep = 25_552;
    let seed = 0x5E95_1501;
    let europe_trip_result = europe_trip.progress_sepsis_recovery(timestep, seed);
    let africa_trip_result = africa_trip.progress_sepsis_recovery(timestep, seed);
    let africa_home_result = africa_home.progress_sepsis_recovery(timestep, seed);
    assert_eq!(europe_trip_result.0, 1);
    assert_eq!(africa_trip_result.0, 1);
    assert_eq!(africa_home_result.0, 1);
    assert_eq!(
        europe_trip_result, africa_trip_result,
        "changing only the travel region must not change sepsis recovery"
    );
    assert_ne!(
        europe_trip_result.2, africa_home_result.2,
        "changing the home region must change the recovery probability witness"
    );
}
