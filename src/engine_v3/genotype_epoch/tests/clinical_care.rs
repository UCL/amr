use super::*;

#[test]
fn clinical_episode_output_observer_uses_real_d17_d18_path_without_model_feedback() {
    let (mut observed, program) = route_test_shard(1);
    let (mut control, _) = route_test_shard(1);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let availability_day = 5_478u64;
    let prepare = |shard: &mut GenotypeShard| {
        reset_route_test_state(
            shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(shard, 1);
        let record = push_route_test_infection(shard, &program, 0, bacteria, 0, 0);
        shard.infections[bacteria].clinical_flags[record] = INFECTION_CLINICAL_SYMPTOMATIC;
        increment_person_count(
            &mut shard.symptomatic_infections_by_person[0],
            &mut shard.symptomatic_people,
        );
        shard.symptomatic_records_by_bacteria[bacteria] += 1;
        shard.infections[bacteria].clearance_duration_days[record] = 5_478;
        shard.acquisition_population.set_infected(bacteria, 0, true);
        shard.immune_clearance = false;
        record
    };
    let observed_record = prepare(&mut observed);
    let control_record = prepare(&mut control);
    observed.treatments.enable_context_tracking();
    observed.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());

    for (day, seed) in [
        (availability_day, 0xA17E_5EED),
        (availability_day + 1, 0xA17E_5EEE),
    ] {
        observed.daily_summary.begin_day(true);
        control.daily_summary.begin_day(true);
        let observed_report = observed.progress_infections(day, seed);
        let control_report = control.progress_infections(day, seed);
        assert_eq!(
            observed_report, control_report,
            "output-only episode observation must not change any D17/D18 counter or checksum"
        );
    }
    assert_eq!(
        observed.infections[bacteria].level[observed_record].to_bits(),
        control.infections[bacteria].level[control_record].to_bits()
    );
    assert_eq!(
        observed.infections[bacteria].clinical_flags[observed_record],
        control.infections[bacteria].clinical_flags[control_record]
    );
    assert_eq!(
        observed.infections[bacteria].clearance_duration_days[observed_record],
        control.infections[bacteria].clearance_duration_days[control_record]
    );
    assert_eq!(
        observed.infections[bacteria].diagnostic_slot[observed_record],
        control.infections[bacteria].diagnostic_slot[control_record]
    );

    let output = observed
        .clinical_episode_outputs
        .take()
        .expect("retained output run must own an episode tracker")
        .finish_horizon();
    let count = |field| {
        output
            .patches
            .iter()
            .filter(|patch| patch.field == field)
            .map(|patch| patch.count)
            .sum::<u64>()
    };
    assert_eq!(output.diagnostic_len_high_water, 1);
    assert_eq!(count(DailyClinicalEpisodeCount::DiagnosticEligible), 1);
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticEligibleCommunity),
        1
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticEligibleHospital),
        0
    );
}

#[test]
fn clinical_episode_death_route_retains_person_bacterium_multiplicity() {
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, 1);
    let availability_day = 5_478u64;
    let bacteria = [
        route_test_bacteria_idx("escherichia_coli"),
        route_test_bacteria_idx("klebsiella_pneumoniae"),
    ];
    for &bacteria_idx in &bacteria {
        let record = push_route_test_infection(&mut shard, &program, 0, bacteria_idx, 0, 0);
        shard.infections[bacteria_idx].clinical_flags[record] |= INFECTION_CLINICAL_SYMPTOMATIC;
        shard.infections[bacteria_idx].clearance_duration_days[record] = availability_day as u16;
        shard
            .acquisition_population
            .set_infected(bacteria_idx, 0, true);
        increment_person_count(
            &mut shard.symptomatic_infections_by_person[0],
            &mut shard.symptomatic_people,
        );
        shard.symptomatic_records_by_bacteria[bacteria_idx] += 1;
    }
    shard.seed_infection_context_stocks();
    assert_eq!(shard.symptomatic_people, 1);
    assert_eq!(shard.symptomatic_infections_by_person[0], 2);
    assert!(bacteria
        .iter()
        .all(|&bacteria_idx| shard.symptomatic_records_by_bacteria[bacteria_idx] == 1));

    shard.daily_summary.begin_day(true);
    shard.clinical_episode_outputs = Some(ClinicalEpisodeOutputTracker::default());
    shard.kill_person(0, availability_day, DEATH_CAUSE_BACKGROUND);
    assert_eq!(shard.alive_by_person[0], 0);
    assert!(
        bacteria.iter().all(|&bacteria_idx| {
            shard
                .person_infections
                .find_bacteria(0, bacteria_idx)
                .is_none()
        }),
        "the production death route must retire both observed infection records"
    );
    assert_eq!(shard.symptomatic_people, 0);
    assert_eq!(shard.symptomatic_infections_by_person[0], 0);
    assert!(
        bacteria
            .iter()
            .all(|&bacteria_idx| shard.symptomatic_records_by_bacteria[bacteria_idx] == 0),
        "death retirement must remove both bacterium-level symptom memberships"
    );
    let tracker = shard
        .clinical_episode_outputs
        .as_ref()
        .expect("death-day observer must retain the output tracker");
    assert!(
        bacteria
            .iter()
            .all(|&bacteria_idx| !tracker.diagnostic_is_open(0, bacteria_idx)),
        "death must close every person/bacterium episode after observing the live records"
    );

    let output = shard
        .clinical_episode_outputs
        .take()
        .expect("retained output run must own an episode tracker")
        .finish_horizon();
    let count = |field| {
        output
            .patches
            .iter()
            .filter(|patch| patch.field == field)
            .map(|patch| patch.count)
            .sum::<u64>()
    };
    assert_eq!(output.diagnostic_len_high_water, 2);
    assert_eq!(count(DailyClinicalEpisodeCount::DiagnosticEligible), 2);
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticEligibleCommunity),
        2
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticEligibleHospital),
        0
    );
}

#[test]
fn diagnostic_cascade_d18_clearance_erases_pre_clearance_effectiveness() {
    let (mut shard, program) = route_test_shard_with_infection_context(1, false, false);
    configure_sepsis_recovery_region_fixture(
        &mut shard,
        &program,
        Region::NorthAmerica,
        Region::NorthAmerica,
    );
    shard.seed_infection_context_stocks();
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("fixture must contain the diagnostic infection")
        .record as usize;
    shard.steady_state_clearance_replacement = false;
    shard.immune_clearance = false;
    shard.infections[bacteria].baseline_change[record] = -1.0;
    shard.infections[bacteria].antibiotic_effect[record] = 0.0;
    shard.infections[bacteria].response_multiplier[record] = 1.0;
    shard.daily_summary.begin_day(true);

    let day = 5_478u32;
    shard.treatments.enable_context_tracking();
    for infection in &mut shard.infections {
        infection.enable_output_activity_tracking();
    }
    let syndrome = shard.infections[bacteria].syndrome[record] as usize;
    let profile_id = shard.infections[bacteria].profile[record];
    let profile = shard.infection_genotypes.profile(bacteria, profile_id);
    let (effective_drug, effective_level) = (0..program.drug_count())
        .find_map(|drug| {
            let level = shard.treatment_program.initial_levels()[drug];
            (current_v1_output_activity_terms(
                &program,
                bacteria,
                drug,
                syndrome,
                level,
                profile[drug],
            )[0] >= EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD)
                .then_some((drug, level))
        })
        .expect("fixture must expose an effective susceptible treatment");
    assert_eq!(
        shard.treatments.start_with_context(
            0,
            effective_drug,
            day,
            effective_level,
            TreatmentUseContext::Targeted,
        ),
        TreatmentStartOutcome::Started
    );
    shard.treatments.rebuild_activity_snapshot();
    let _ = shard.apply_activity(u64::from(day), 0xD1A6_C1EA);
    assert_ne!(
        shard.infections[bacteria].output_effective_drug_mask(record)
            & shard.treatments.current_mask(0),
        0,
        "the D16 control snapshot must be effective before D18"
    );

    let mut tracker = ClinicalEpisodeOutputTracker::default();
    tracker.observe_diagnostic(
        day - 1,
        true,
        0,
        bacteria,
        false,
        true,
        false,
        false,
        false,
        false,
        true,
    );
    shard.clinical_episode_outputs = Some(tracker);

    let progression = shard.progress_infections(u64::from(day), 0xA17E_5EED);
    assert_eq!(progression.clearance_candidates, 1);
    assert!(shard.person_infections.find_bacteria(0, bacteria).is_none());
    assert!(
        !shard
            .clinical_episode_outputs
            .as_ref()
            .expect("clearance observer must retain the output tracker")
            .diagnostic_is_open(0, bacteria),
        "same-day D18 clearance must close the prior person/bacterium episode"
    );

    let output = shard
        .clinical_episode_outputs
        .take()
        .expect("retained output run must own an episode tracker")
        .finish_horizon();
    let count = |field| {
        output
            .patches
            .iter()
            .filter(|patch| patch.field == field)
            .map(|patch| patch.count)
            .sum::<u64>()
    };
    assert_eq!(
        output.diagnostic_len_high_water, 1,
        "same-day D18 clearance must close the prior episode without creating a new entry"
    );
    assert_eq!(count(DailyClinicalEpisodeCount::DiagnosticEligible), 1);
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticTargetedTreatment),
        0,
        "current-v1 clears activity before observing the diagnostic cascade"
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::DiagnosticEffectiveTargetedTreatment),
        0,
        "a pre-clearance D16 snapshot cannot survive physical D18 clearance"
    );
}

#[test]
fn post_d18_clinical_reconciliation_classifies_clearance_as_recovery() {
    let (mut shard, program) = route_test_shard_with_infection_context(1, false, false);
    configure_sepsis_recovery_region_fixture(
        &mut shard,
        &program,
        Region::NorthAmerica,
        Region::NorthAmerica,
    );
    shard.seed_infection_context_stocks();
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = shard
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("fixture must contain the septic infection")
        .record as usize;
    shard.steady_state_clearance_replacement = false;
    shard.immune_clearance = false;
    shard.infections[bacteria].baseline_change[record] = -1.0;
    shard.infections[bacteria].antibiotic_effect[record] = 0.0;
    shard.infections[bacteria].response_multiplier[record] = 1.0;
    shard.daily_summary.begin_day(true);
    let day = 5_478u32;
    for infection in &mut shard.infections {
        infection.enable_output_activity_tracking();
    }
    let syndrome = shard.infections[bacteria].syndrome[record] as usize;
    let profile_id = shard.infections[bacteria].profile[record];
    let profile = shard.infection_genotypes.profile(bacteria, profile_id);
    let (effective_drug, effective_level) = (0..program.drug_count())
        .find_map(|drug| {
            let level = shard.treatment_program.initial_levels()[drug];
            (current_v1_output_activity_terms(
                &program,
                bacteria,
                drug,
                syndrome,
                level,
                profile[drug],
            )[0] >= EFFECTIVE_THERAPY_ACTIVITY_THRESHOLD)
                .then_some((drug, level))
        })
        .expect("fixture must expose an effective susceptible treatment");
    assert_eq!(
        shard
            .treatments
            .start(0, effective_drug, day, effective_level),
        TreatmentStartOutcome::Started
    );
    shard.treatments.rebuild_activity_snapshot();
    let _ = shard.apply_activity(u64::from(day), 0xB22A_C71F);
    assert!(
        shard.infections[bacteria].output_effective_drug_mask(record) & (1u64 << effective_drug)
            != 0,
        "the D16 control snapshot must be effective before D18"
    );
    assert!(shard.treatments.stop(0, effective_drug).is_some());
    assert_eq!(
        shard.infections[bacteria].output_effective_drug_mask(record)
            & shard.treatments.current_mask(0),
        0,
        "a stopped course cannot expose its stored D16 activity"
    );
    assert_eq!(
        shard
            .treatments
            .start(0, effective_drug, day, effective_level),
        TreatmentStartOutcome::Started
    );
    assert_ne!(
        shard.infections[bacteria].output_effective_drug_mask(record)
            & shard.treatments.current_mask(0),
        0,
        "restarting the same drug exposes its still-stored D16 activity"
    );
    shard.treatments.rebuild_activity_snapshot();
    let mut tracker = ClinicalEpisodeOutputTracker::default();
    tracker.start_sepsis(
        day,
        true,
        0,
        bacteria,
        DailyClinicalEpisodeCount::SepsisOnsetNoAntibiotic,
        false,
    );
    shard.clinical_episode_outputs = Some(tracker);

    let progression = shard.progress_infections(u64::from(day), 0xA17E_5EED);
    assert_eq!(progression.clearance_candidates, 1);
    assert!(shard.person_infections.find_bacteria(0, bacteria).is_none());
    shard.observe_clinical_effective_therapy(u64::from(day));
    shard.reconcile_recovered_clinical_episodes();

    let output = shard
        .clinical_episode_outputs
        .take()
        .expect("retained output run must own an episode tracker")
        .finish_horizon();
    let count = |field| {
        output
            .patches
            .iter()
            .filter(|patch| patch.field == field)
            .map(|patch| patch.count)
            .sum::<u64>()
    };
    assert_eq!(
        count(DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeRecovery),
        1
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::SepsisNoEffectiveBeforeCensoring),
        0
    );
    assert_eq!(
        count(DailyClinicalEpisodeCount::SepsisEffectiveLaterSameDay),
        0,
        "D18 clearance must erase activity before the surviving-person output boundary"
    );
    assert_eq!(output.horizon_censored, 0);
}

#[cfg(all(
    feature = "native-c-kernels",
    target_arch = "x86_64",
    target_os = "linux"
))]
#[test]
fn current_demography_stable_day_source_bound_treated_native_full_matches_scalar_postprocessing() {
    assert!(
        cross_group_geometric_avx512_available(),
        "The native build requires AVX-512 support"
    );
    const PEOPLE: usize = 1_024;
    const SEED: u64 = 0xA17E_5EED;
    const DAY: u64 = 25_550;
    // Disable only local persistence in the shared parameter store so
    // both cases can enter full evaluation. All other values retain their
    // compiled defaults. Building both programs and the profile exchange
    // from one store prevents an exchange-only override.
    let mut map = crate::config::PARAMETERS.clone();
    map.insert("local_mechanism_persistence_enabled".to_string(), 0.0);
    let store = crate::config::parameter_store_from_map_for_test(&map);
    let build_shard = |native_full: bool| {
        let mut config = route_test_config(PEOPLE);
        config.initialization =
            GenotypeEpochInitialization::CurrentDemography { seed: 0xC0DD_E5EED };
        let (mut shard, _) = route_test_shard_with_store_and_config(&store, config, true, true);
        // Source-bound persistence contract: the exchange's typed
        // parameters equal the compiled acquisition program's, and
        // zeroing only the enable flag preserves the untouched compiled
        // default mass 10.0 and cap 0.10 bit-for-bit — explicitly NOT
        // the all-zero DISABLED constant — while persistence itself is
        // inactive on both surfaces.
        let compiled = shard.acquisition_program.local_persistence_params();
        let bound = shard.profile_exchange.local_persistence_params_for_test();
        assert_eq!(
            bound, compiled,
            "exchange persistence must derive from the compiled acquisition program"
        );
        assert!(!bound.enabled, "only the enable flag was zeroed");
        assert_eq!(
            bound.virtual_profile_mass.to_bits(),
            10.0_f64.to_bits(),
            "the untouched compiled default mass survives bit-for-bit"
        );
        assert_eq!(
            bound.max_sampling_probability.to_bits(),
            0.10_f64.to_bits(),
            "the untouched compiled default cap survives bit-for-bit"
        );
        assert_ne!(
            bound,
            crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
            "the bound parameters are not the all-zero DISABLED constant"
        );
        assert!(!shard.profile_exchange.local_persistence_active());
        assert!(
            !shard.acquisition_program.local_persistence_active(),
            "the compiled program must agree that persistence is inactive"
        );
        shard.acquisition_events = true;
        shard.microbiome_clearance = true;
        shard.acquisition_clearance_lower_bound = true;
        // Identical native decomposition/traversal/candidate route on
        // both legs; only the post-processing (native full evaluation vs
        // scalar) differs.
        shard.acquisition_canonical_group_snapshot = true;
        shard.acquisition_decomposition = true;
        shard.acquisition_native_traversal_avx512 = true;
        shard.acquisition_quad_traversal_avx512 = true;
        shard.acquisition_native_postprocess_avx512 = true;
        shard.acquisition_native_full_evaluation = native_full;
        // Deterministic above-threshold treatment exposures for every
        // and only live person, seeded identically on both legs BEFORE
        // the activity-snapshot rebuild, so treatment-aware
        // post-processing is genuinely exercised. Live people come from
        // the shard's actual live-state source, never an age-sign proxy.
        let initial_level = shard.treatment_program.initial_levels()[0];
        assert!(
            initial_level.is_finite() && initial_level > 0.1,
            "the seeded exposure must be finite and above the native on-drug threshold"
        );
        let live_by_person: Vec<bool> = shard
            .alive_by_person
            .iter()
            .map(|&alive| alive != 0)
            .collect();
        let mut treated_people = 0usize;
        for person in 0..shard.people {
            if live_by_person[person] {
                assert_eq!(
                    shard.treatments.start(person, 0, DAY as u32, initial_level),
                    TreatmentStartOutcome::Started,
                    "a fresh shard starts every live person's exposure exactly once"
                );
                treated_people += 1;
            }
        }
        assert!(treated_people > 0, "the fixture must treat live people");
        shard.treatments.rebuild_activity_snapshot();
        // After the single snapshot rebuild, the typed treated-person
        // mask — the same typed over-threshold accessor the native
        // baseline route consumes — equals the saved live-person mask.
        let mask_words = shard.people.div_ceil(64);
        let mut live_mask = vec![0u64; mask_words];
        for (person, &live) in live_by_person.iter().enumerate() {
            if live {
                live_mask[person / 64] |= 1u64 << (person % 64);
            }
        }
        let mut treated_mask = vec![0u64; mask_words];
        for person in shard.treatments.activity_people_over_level(0.1) {
            treated_mask[person as usize / 64] |= 1u64 << (person % 64);
        }
        assert_eq!(
            treated_mask, live_mask,
            "the typed treated-person mask equals the saved live-person mask"
        );
        assert_eq!(
            shard.treatments.activity_snapshot_exposures().len(),
            treated_people,
            "every treated live person contributes exactly one exposure"
        );
        assert!(
            shard.treatments.activity_snapshot_native_compatible(),
            "the activity snapshot must be representable for the native full route"
        );
        // A collection day (production `begin_day(collect_calibration)`
        // semantics): the on-drug words feeding the native baseline
        // kernels and every daily record require the enabled summary.
        shard.daily_summary.begin_day(true);
        // Production collection-day ordering (5482-5485): the daily
        // current-drug bitset is prepared from the typed current-
        // treatment source BEFORE acquisition, so scalar per-person
        // clearance recording classifies on/off drug exactly like the
        // native aggregate report.
        shard
            .daily_summary
            .prepare_current_drug_people(shard.treatments.current_people());
        shard
    };
    let run_leg = |native_full: bool| {
        // Two fresh identical repetitions per leg for determinism.
        let mut first = build_shard(native_full);
        let first_report = first.apply_acquisition_events(DAY, SEED);
        let mut second = build_shard(native_full);
        let second_report = second.apply_acquisition_events(DAY, SEED);
        let first_state = normalized_microbiome_state(&first);
        assert_eq!(
            first_state,
            normalized_microbiome_state(&second),
            "same-leg repetitions must be deterministic"
        );
        // Every nonduration acquisition/treatment result used by the
        // proof must repeat exactly: the complete semantic generation
        // reports, the treated/clearance/prevention counters, both
        // actual-route witnesses, and all four persistence counters.
        assert_eq!(
            first_report.microbiome, second_report.microbiome,
            "same-leg microbiome generation reports must repeat"
        );
        assert_eq!(
            first_report.infection, second_report.infection,
            "same-leg infection generation reports must repeat"
        );
        assert_eq!(
            first_report.microbiome_treated_events, second_report.microbiome_treated_events,
            "same-leg treated event counts must repeat"
        );
        assert_eq!(
            first_report.treated_baseline_clearances, second_report.treated_baseline_clearances,
            "same-leg treated baseline clearances must repeat"
        );
        assert_eq!(
            first_report.same_day_microbiome_clearances,
            second_report.same_day_microbiome_clearances,
            "same-leg total same-day clearances must repeat"
        );
        assert_eq!(
            first_report.same_day_treated_microbiome_clearances,
            second_report.same_day_treated_microbiome_clearances,
            "same-leg treated same-day clearances must repeat"
        );
        assert_eq!(
            first_report.infection_prevented, second_report.infection_prevented,
            "same-leg infection-prevention counts must repeat"
        );
        assert_eq!(
            first_report.scalar_postprocess_applies, second_report.scalar_postprocess_applies,
            "same-leg scalar postprocess route witnesses must repeat"
        );
        assert_eq!(
            first_report.native_full_evaluations, second_report.native_full_evaluations,
            "same-leg native full route witnesses must repeat"
        );
        assert_eq!(
            first_report.local_persistence_sample_hits_carriage,
            second_report.local_persistence_sample_hits_carriage,
            "same-leg carriage sample hits must repeat"
        );
        assert_eq!(
            first_report.local_persistence_sample_hits_infection,
            second_report.local_persistence_sample_hits_infection,
            "same-leg infection sample hits must repeat"
        );
        assert_eq!(
            first_report.local_persistence_incorporations_carriage,
            second_report.local_persistence_incorporations_carriage,
            "same-leg carriage incorporations must repeat"
        );
        assert_eq!(
            first_report.local_persistence_incorporations_infection,
            second_report.local_persistence_incorporations_infection,
            "same-leg infection incorporations must repeat"
        );
        // Persistence is inactive at the source: all four
        // sample/incorporation counters are exactly zero in every
        // repetition of both route legs.
        for report in [&first_report, &second_report] {
            assert_eq!(
                (
                    report.local_persistence_sample_hits_carriage,
                    report.local_persistence_sample_hits_infection,
                    report.local_persistence_incorporations_carriage,
                    report.local_persistence_incorporations_infection,
                ),
                (0, 0, 0, 0),
                "no local-persistence sampling or incorporation may fire"
            );
        }
        // Complete the SAME end-to-end route for both repetitions and
        // prove same-leg determinism of progression and the accepted
        // phase-aware committed daily/context projections — the same
        // evidence compared across legs, never a weaker open-coded path.
        let (first_progression, first_evidence) = complete_post_frontier_work(
            &mut first,
            DAY,
            DayFixtureKind::StableDayTreatedParity,
            SEED,
        );
        let first_committed = finalize_committed_day(
            &mut first,
            first_evidence,
            DayFixtureKind::StableDayTreatedParity,
            DAY,
            0,
            0,
        );
        let (second_progression, second_evidence) = complete_post_frontier_work(
            &mut second,
            DAY,
            DayFixtureKind::StableDayTreatedParity,
            SEED,
        );
        let second_committed = finalize_committed_day(
            &mut second,
            second_evidence,
            DayFixtureKind::StableDayTreatedParity,
            DAY,
            0,
            0,
        );
        assert_eq!(
            first_progression, second_progression,
            "same-leg route-neutral progression outputs must repeat"
        );
        assert_eq!(
            first_committed, second_committed,
            "same-leg committed daily rows and all eight infection-context \
             vectors must repeat"
        );
        (first, first_report, first_progression, first_committed)
    };
    let (scalar, scalar_report, scalar_progression, scalar_committed) = run_leg(false);
    let (native, native_report, native_progression, native_committed) = run_leg(true);
    // Non-vacuity: acquisition events, treated events, and at least one
    // treatment-dependent clearance on BOTH legs.
    assert!(
        native_report.microbiome.events + native_report.infection.events > 0,
        "the stable-day route must produce events for a non-vacuous comparison"
    );
    assert!(
        scalar_report.microbiome_treated_events > 0 && native_report.microbiome_treated_events > 0,
        "treatment-aware post-processing must observe treated events on both legs"
    );
    assert!(
        scalar_report.same_day_treated_microbiome_clearances
            > scalar_report.treated_baseline_clearances
            && native_report.same_day_treated_microbiome_clearances
                > native_report.treated_baseline_clearances,
        "the treatment-dependent clearance component must be positive on each leg"
    );
    // The ACTUAL route taken, observed from the kernel results — never
    // inferred from the requested flags: (scalar postprocess, native
    // full) must be exactly (1, 0) and (0, 1).
    assert_eq!(
        (
            scalar_report.scalar_postprocess_applies,
            scalar_report.native_full_evaluations
        ),
        (1, 0),
        "the scalar leg must apply through native post-processing once and never fully evaluate"
    );
    assert_eq!(
        (
            native_report.scalar_postprocess_applies,
            native_report.native_full_evaluations
        ),
        (0, 1),
        "the native leg must fully evaluate once and never take the scalar postprocess route"
    );
    assert_eq!(
        normalized_microbiome_state(&scalar),
        normalized_microbiome_state(&native),
        "native full evaluation and scalar post-processing must leave \
         identical occupied microbiome state"
    );
    assert_eq!(
        scalar_report.microbiome.events, native_report.microbiome.events,
        "microbiome event counts must agree across routes"
    );
    assert_eq!(
        scalar_report.infection.events, native_report.infection.events,
        "infection event counts must agree across routes"
    );
    assert_eq!(
        scalar_report.microbiome_treated_events, native_report.microbiome_treated_events,
        "treated event counts must agree across routes"
    );
    assert_eq!(
        scalar_report.treated_baseline_clearances, native_report.treated_baseline_clearances,
        "baseline clearance counts must agree across routes"
    );
    assert_eq!(
        scalar_report.same_day_microbiome_clearances, native_report.same_day_microbiome_clearances,
        "total same-day clearance counts must agree across routes"
    );
    assert_eq!(
        scalar_report.same_day_treated_microbiome_clearances,
        native_report.same_day_treated_microbiome_clearances,
        "treated same-day clearance counts must agree across routes"
    );
    assert_eq!(
        scalar_report.infection_prevented, native_report.infection_prevented,
        "infection-prevention counts must agree across routes"
    );
    // The accepted phase-aware continuation/finalizer ran inside each
    // leg for both repetitions: exactly one committed daily row and one
    // matching infection-context row at epoch 25_550 — every daily
    // field and all eight context vectors must agree across routes.
    assert_eq!(
        scalar_progression, native_progression,
        "route-neutral microbiome progression outputs must agree across routes"
    );
    assert_eq!(
        scalar_committed, native_committed,
        "the committed daily row, infection-context row, and route-neutral \
         state must agree across routes"
    );
}

// ------------------------------------------------------------------
// Supportive care for a single person with an active infection
// ------------------------------------------------------------------

/// One controlled single-person base for the under-care proof: no
/// residual constructor state, one forced active above-EPS infection
/// per requested bacterium with every level pinned, and the acquisition
/// context carrying the requested hospital flag (the onset hospital
/// source). Returns the shard, the person, and each bacterium's record
/// in request order.
fn under_care_base(
    in_hospital_context: bool,
    bacteria: &[usize],
) -> (GenotypeShard, usize, Vec<usize>) {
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
        vec![AcquisitionPersonContext::new(0, 0, in_hospital_context); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    shard.acquisition_events = true;
    let person = 0usize;
    // The pinned fresh stream passes every positive human-reservoir
    // probability: its human-gate draw is exactly 0.0 (the same pinned
    // stream the lingering fixture binds fail-closed).
    let fresh_stream = 0x24e0_a7a0_b865_909cu64;
    let context = shard.acquisition_population.context(person);
    for &bacterium in bacteria {
        assert!(
            shard
                .acquisition_program
                .infection_human_reservoir_probability(bacterium, in_hospital_context)
                > 0.0,
            "the pinned fresh stream needs a positive human-reservoir probability"
        );
    }
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = bacteria
        .iter()
        .map(|&bacterium| {
            AcquisitionEvent::new_for_test(person as u32, bacterium as u8, context, fresh_stream)
        })
        .collect();
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(25_550, 0xA17E_5EED);
    assert_eq!(
        report.infection.events as usize,
        bacteria.len(),
        "every forced infection must land"
    );
    let records = bacteria
        .iter()
        .map(|&bacterium| {
            let record = shard
                .person_infections
                .find_bacteria(person, bacterium)
                .expect("the fresh record must exist")
                .record as usize;
            shard.infections[bacterium].level[record] = 1.0;
            record
        })
        .collect::<Vec<_>>();
    (shard, person, records)
}

/// Arrange the exact production septic flag state for one record,
/// wiping any draw-created residue first so the arrangement is identical
/// under every care case.
fn under_care_flag_septic(shard: &mut GenotypeShard, bacteria: usize, record: usize) {
    let person = shard.infections[bacteria].person[record] as usize;
    shard.infections[bacteria].clinical_flags[record] &= !INFECTION_CLINICAL_SEPSIS;
    shard.sepsis_infections_by_person[person] = 0;
    shard.sepsis_people = 0;
    shard.sepsis_records_by_bacteria[bacteria] = 0;
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CLINICAL_SEPSIS;
    shard.infections[bacteria].sepsis_duration_days[record] = 0;
    increment_person_count(
        &mut shard.sepsis_infections_by_person[person],
        &mut shard.sepsis_people,
    );
    shard.sepsis_records_by_bacteria[bacteria] += 1;
}

/// Run the real sepsis-onset route on a two-bacteria fixture under one
/// care arrangement and return the production onset checksum — a pure
/// deterministic fold of every evaluated onset probability, independent
/// of draw outcomes. The identified case identifies the OTHER bacterium
/// (1), never the septic candidate (0).
fn under_care_onset_checksum(
    hospital_context: bool,
    drug: bool,
    identified: bool,
    strip_identified: bool,
) -> u64 {
    let (mut shard, person, records) = under_care_base(hospital_context, &[0, 1]);
    if drug {
        assert_eq!(
            shard.treatments.start(person, 0, 25_551, 1.0),
            TreatmentStartOutcome::Started,
            "the unrelated antibiotic starts on the fresh store"
        );
    }
    if identified {
        under_care_identify(&mut shard, 1, records[1]);
        if strip_identified {
            // The real production down-cross strip removes the clinical/
            // diagnostic membership of a below-EPS record, so a stale
            // identification no longer qualifies.
            shard.strip_infection_clinical_state(1, records[1]);
            assert_eq!(
                shard.identified_infections_by_person[person], 0,
                "the strip removes the stale identification"
            );
        }
    }
    let (evaluations, _, checksum) = shard.progress_sepsis_onset(25_551, 0x5E95_0001);
    assert_eq!(evaluations, 2, "both active records are onset candidates");
    checksum
}

/// Run the real onset observation on a one-bacteria fixture, flag the
/// record septic through the exact production arrangement, observe the
/// acute mortality state through the same route, optionally mutate care
/// BETWEEN onset and mortality, then run the real sepsis-mortality
/// route. Returns (onset checksum, mortality checksum).
fn under_care_mortality_case(
    drug_before_onset: bool,
    hospital_admit: bool,
    identified: bool,
    drug_after_onset: Option<bool>,
) -> (u64, u64) {
    let (mut shard, person, records) = under_care_base(false, &[0]);
    if drug_before_onset {
        assert_eq!(
            shard.treatments.start(person, 0, 25_551, 1.0),
            TreatmentStartOutcome::Started,
            "the unrelated antibiotic starts on the fresh store"
        );
    }
    if hospital_admit {
        // The mortality hospital source is the care population, NOT the
        // acquisition context (which stays non-hospital here).
        assert!(shard.care_population.admit(person, 25_551));
    }
    if identified {
        // The official rule counts ANY identified active infection,
        // including the septic bacterium itself.
        under_care_identify(&mut shard, 0, records[0]);
    }
    let (evaluations, _, onset_checksum) = shard.progress_sepsis_onset(25_551, 0x5E95_0001);
    assert_eq!(
        evaluations, 1,
        "the single active record is the onset candidate"
    );
    under_care_flag_septic(&mut shard, 0, records[0]);
    // The same route's observation stage now populates the acute
    // mortality state from the flagged record.
    shard.progress_sepsis_onset(25_551, 0x5E95_0001);
    match drug_after_onset {
        Some(true) => assert_eq!(
            shard.treatments.start(person, 0, 25_551, 1.0),
            TreatmentStartOutcome::Started,
            "care is added between onset and mortality"
        ),
        Some(false) => assert!(
            shard.treatments.stop(person, 0).is_some(),
            "care is removed between onset and mortality"
        ),
        None => {}
    }
    let report = shard.progress_mortality(25_551, 0x5E95_0002);
    // Purity: the only variable checksum folds are the sepsis
    // probability and its causal death consequence — drug 0 carries zero
    // toxicity hazard and the septic record has no non-sepsis exposure.
    assert_eq!(
        report.toxicity_candidates, 0,
        "drug 0 has zero toxicity hazard"
    );
    assert_eq!(report.deaths_drug_toxicity, 0);
    assert_eq!(report.deaths_infection_non_sepsis, 0);
    (onset_checksum, report.checksum)
}

#[test]
fn supportive_medical_care_matches_official_onset_and_mortality_observation_points() {
    // Non-vacuity: every configured log-odds this proof distinguishes is
    // nonzero, so no equality below holds vacuously.
    let globals = crate::config::global_scalars_from_map_for_test(&crate::config::PARAMETERS);
    assert_ne!(globals.log_odds_sepsis_onset_not_under_care, 0.0);
    assert_ne!(globals.log_odds_sepsis_onset_hospitalized, 0.0);
    assert_ne!(globals.sepsis_death_log_odds_not_under_care, 0.0);

    // ---- official truth table at the onset observation point --------
    let onset_none = under_care_onset_checksum(false, false, false, false);
    let onset_drug = under_care_onset_checksum(false, true, false, false);
    let onset_hospital = under_care_onset_checksum(true, false, false, false);
    let onset_hospital_drug = under_care_onset_checksum(true, true, false, false);
    let onset_identified = under_care_onset_checksum(false, false, true, false);
    let onset_identified_drug = under_care_onset_checksum(false, true, true, false);
    let onset_stale = under_care_onset_checksum(false, false, true, true);
    assert_ne!(
        onset_none, onset_drug,
        "an unrelated antibiotic removes the onset no-care penalty"
    );
    assert_ne!(
        onset_none, onset_hospital,
        "hospitalization changes the onset probability"
    );
    assert_ne!(
        onset_none, onset_identified,
        "an identified infection in a different active bacterium removes the penalty"
    );
    assert_eq!(
        onset_hospital, onset_hospital_drug,
        "hospital-only already qualifies as care at onset: adding a drug changes nothing"
    );
    assert_eq!(
        onset_drug, onset_identified,
        "the care sources are one OR boolean at onset"
    );
    assert_eq!(
        onset_drug, onset_identified_drug,
        "a second care source does not stack at onset"
    );
    assert_ne!(
        onset_hospital, onset_drug,
        "the separate hospital risk covariate still contributes at onset"
    );
    assert_eq!(
        onset_stale, onset_none,
        "a stale or below-EPS identification does not qualify at onset"
    );

    // ---- both observation points and both timing directions ---------
    let (onset_ck_none, mort_none) = under_care_mortality_case(false, false, false, None);
    let (onset_ck_drug, mort_drug) = under_care_mortality_case(true, false, false, None);
    let (_, mort_hospital) = under_care_mortality_case(false, true, false, None);
    let (_, mort_hospital_drug) = under_care_mortality_case(true, true, false, None);
    let (_, mort_identified) = under_care_mortality_case(false, false, true, None);
    // Care added between onset and mortality.
    let (onset_ck_added, mort_added) = under_care_mortality_case(false, false, false, Some(true));
    // Care removed between onset and mortality.
    let (onset_ck_removed, mort_removed) =
        under_care_mortality_case(true, false, false, Some(false));

    // The onset observation point sees then-current state BEFORE the
    // same-day treatment change...
    assert_eq!(
        onset_ck_added, onset_ck_none,
        "onset ran before the drug was added"
    );
    assert_eq!(
        onset_ck_removed, onset_ck_drug,
        "onset ran while the drug was still current"
    );
    assert_ne!(
        onset_ck_none, onset_ck_drug,
        "the onset observation point itself responds to care state"
    );
    // ...and the mortality observation point recomputes from then-current
    // state AFTER the change — never a cached onset value.
    assert_ne!(
        mort_none, mort_drug,
        "antibiotic care reaches the mortality caller"
    );
    assert_ne!(
        mort_none, mort_hospital,
        "hospital care reaches the mortality caller through the care population"
    );
    assert_ne!(
        mort_none, mort_identified,
        "identified-infection care reaches the mortality caller"
    );
    assert_eq!(
        mort_hospital, mort_hospital_drug,
        "hospital-only already qualifies as care at mortality: adding a drug changes nothing"
    );
    assert_eq!(
        mort_drug, mort_identified,
        "the care sources are one OR boolean at mortality"
    );
    assert_eq!(
        mort_added, mort_drug,
        "care added between onset and mortality is seen at mortality"
    );
    assert_eq!(
        mort_removed, mort_none,
        "care removed between onset and mortality is seen at mortality"
    );
}

// ------------------------------------------------------------------
// Post-infection counters across successive worker run lengths
// ------------------------------------------------------------------

/// Drive one fresh reconstruction of the sealed day-zero fresh /
/// day-one retirement/reacquisition fixture through exactly one continuous
/// production worker run of `prefix` passes from epoch 7, and return
/// the aggregate post-infection counters `(evaluations, drug_used)`.
/// Never clones a partially run shard and never calls the evaluator
/// directly.
fn replacement_worker_prefix_case(used: bool, prefix: usize) -> (u64, u64) {
    let (mut shard, _program) = route_test_shard(64);
    assert_eq!(shard.people, 64, "pinned population");
    assert_eq!(shard.worker_id, 0, "pinned worker index");
    assert_eq!(shard.global_start, 0, "pinned global start");
    // Deterministic route premises: the constructor's
    // environment-sensitive route flags equal the intended test values;
    // the process-global environment is never mutated.
    assert!(
        !shard.acquisition_stage_timing,
        "deterministic premise: acquisition stage timing is disabled"
    );
    assert!(
        !acquisition_diagnostic_checksum_enabled(),
        "deterministic premise: the acquisition diagnostic checksum is disabled"
    );
    assert!(
        fused_new_pair_resistance_enabled(),
        "deterministic premise: fused new-pair resistance is enabled by default"
    );
    assert!(
        acquisition_direct_microbiome_commit_enabled(),
        "deterministic premise: direct microbiome commit is enabled by default"
    );
    assert!(
        deferred_carrier_reconciliation_enabled(),
        "deterministic premise: deferred carrier reconciliation is enabled by default"
    );

    // Exactly one constructor-setup snapshot rebuild before any
    // snapshot getter; the site is recorded immediately after the real
    // rebuild. Complete baseline capture and target selection happen
    // before any route write.
    shard.treatments.rebuild_activity_snapshot();
    shard.snapshot_rebuild_sites.constructor_setup += 1;

    // The sealed accepted census: exactly two live records and two
    // owners, exactly the sorted pairs, with exact link mapping.
    let mut census: Vec<(usize, usize)> = shard
        .infections
        .iter()
        .enumerate()
        .flat_map(|(bacterium, slab)| {
            (0..slab.len()).map(move |record| (slab.person[record] as usize, bacterium))
        })
        .collect();
    census.sort();
    assert_eq!(
        census,
        vec![(37, 8), (54, 26)],
        "the sealed SyntheticStress seed census"
    );
    let live_records: usize = shard.infections.iter().map(|slab| slab.len()).sum();
    assert_eq!(live_records, 2, "exactly two live baseline records");
    assert_eq!(
        shard.person_infections.len(),
        live_records,
        "owner count equals live-record count at baseline"
    );
    let census_link_first = shard
        .person_infections
        .find_bacteria(37, 8)
        .expect("the first census owner")
        .link;
    let census_link_second = shard
        .person_infections
        .find_bacteria(54, 26)
        .expect("the second census owner")
        .link;
    assert_eq!(census_link_first, 0, "the exact baseline link mapping");
    assert_eq!(census_link_second, 1, "the exact baseline link mapping");
    assert!(
        shard
            .post_infection_evaluations
            .projected_pending_entries_for_test()
            .is_empty(),
        "the baseline pending wheel is empty"
    );
    assert!(
        (0..shard.people).all(
            |person| (0..shard.program.bacteria_count()).all(|bacterium| {
                shard
                    .post_infection_evaluations
                    .scheduled_start_day_and_generation(person, bacterium)
                    .is_none()
                    && shard
                        .post_infection_evaluations
                        .result_for_test(person, bacterium)
                        .is_none()
            })
        ),
        "the baseline post records are empty"
    );
    assert_eq!(
        shard.treatments.history_record_count(),
        0,
        "no non-target baseline treatment exists"
    );
    assert!(
        (0..shard.people).all(|person| shard
            .treatments
            .activity_exposures_for_person(person)
            .is_empty()),
        "all 64 baseline activity rows are empty"
    );
    // The sealed unrelated-record identities: exact streams and
    // baseline clearance durations for both census records.
    for &(census_person, census_bacterium, census_stream, census_duration) in &[
        (37usize, 8usize, 0x29C8_06EB_7A3B_C7D6u64, 10u16),
        (54usize, 26usize, 0xD309_25B2_6B7F_7907u64, 6u16),
    ] {
        let record = shard
            .person_infections
            .find_bacteria(census_person, census_bacterium)
            .expect("each census record has an owner")
            .record as usize;
        assert_eq!(
            shard.infections[census_bacterium].stream[record], census_stream,
            "the sealed census stream for person {census_person} bacterium {census_bacterium}"
        );
        assert_eq!(
            shard.infections[census_bacterium].clearance_duration_days[record],
            census_duration,
            "the sealed baseline clearance duration for person {census_person} bacterium {census_bacterium}"
        );
    }

    // The real selector: compute the first ascending local person
    // satisfying the complete predicate; assert the computed result is
    // exactly the sealed literal person 1, never assigned.
    let (person, context) = (0..shard.people)
        .find_map(|candidate| {
            let alive = shard.age_days_at_anchor_by_person[candidate] >= 0;
            let young = shard.age_days_at_anchor_by_person[candidate] < 10 * 365;
            let untreated = shard
                .treatments
                .activity_exposures_for_person(candidate)
                .is_empty();
            let no_microbiome = !shard.microbiomes.contains(candidate, 0);
            let no_infection = !shard.acquisition_population.is_infected(0, candidate)
                && shard
                    .person_infections
                    .find_bacteria(candidate, 0)
                    .is_none();
            let eligible = shard
                .acquisition_program
                .infection_human_reservoir_probability(0, {
                    let context = shard.acquisition_population.context(candidate);
                    context.in_hospital
                })
                > 0.0;
            (alive && young && untreated && no_microbiome && no_infection && eligible)
                .then(|| (candidate, shard.acquisition_population.context(candidate)))
        })
        .expect("an eligible selected person exists");
    assert_eq!(person, 1, "the computed selection is exactly person 1");
    assert_eq!(
        shard.age_days_at_anchor_by_person[0], 26506,
        "person 0 is rejected by age"
    );
    assert!(
        shard.microbiomes.contains(0, 0),
        "person 0 is rejected by existing bacterium-zero carriage"
    );
    let bacteria = 0usize;
    assert_eq!(
        shard.age_days_at_anchor_by_person[person], 870,
        "the pinned target age days"
    );
    assert_eq!(
        shard.region_living_by_person[person], 4,
        "the pinned target region"
    );
    assert_eq!(context.age_bucket, 1, "the pinned target age bucket");
    assert!(
        !context.in_hospital,
        "the pinned target is not hospitalized"
    );
    let reservoir_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, false);
    assert!(
        reservoir_probability > 0.0,
        "a positive community reservoir route exists"
    );
    assert_eq!(
        reservoir_probability.to_bits(),
        0x3FD3_3333_3333_3333,
        "the pinned community human-reservoir probability bits"
    );
    let drug_zero_initial_level = shard.treatment_program.initial_levels()[0];
    assert_eq!(
        drug_zero_initial_level.to_bits(),
        0x4024_0000_0000_0000,
        "the pinned drug-zero initial-level bits"
    );

    // The truthful ordered route writes: each actual old value is
    // observed and asserted, then mutated, then emitted.
    assert!(!shard.acquisition_events, "observed route default");
    shard.acquisition_events = true;
    assert!(shard.immune_clearance, "observed route default");
    shard.immune_clearance = false;
    assert!(
        shard.steady_state_clearance_replacement,
        "observed route default"
    );
    shard.steady_state_clearance_replacement = false;
    assert!(shard.microbiome_clearance, "observed route default");
    shard.microbiome_clearance = false;
    assert!(shard.clinical_progression, "observed route default");
    shard.clinical_progression = false;
    assert!(shard.testing, "observed route default");
    shard.testing = false;
    assert!(shard.hospitalization, "observed route default");
    shard.hospitalization = false;

    // Neutralize only the two sealed unrelated records: baseline_change
    // and antibiotic_effect become exact zero so they cannot clear,
    // replace, schedule, or affect the three-day horizon.
    for &(census_person, census_bacterium) in &census {
        let record = shard
            .person_infections
            .find_bacteria(census_person, census_bacterium)
            .expect("each census record has an owner")
            .record as usize;
        shard.infections[census_bacterium].baseline_change[record] = 0.0;
        shard.infections[census_bacterium].antibiotic_effect[record] = 0.0;
    }

    // The fresh day-zero event through the real acquisition writer.
    let fresh_stream = 0x24E0_A7A0_B865_909Cu64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        fresh_stream,
    )];
    shard.daily_summary.begin_day(false);
    let fresh_report = shard.apply_acquisition_events(0, 0xA17E_5EED);
    assert_eq!(
        fresh_report.infection.events, 1,
        "one fresh infection event"
    );
    let target_record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the fresh target owner")
        .record as usize;
    let target_link = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the fresh target owner")
        .link;
    assert_eq!(
        target_link, 2,
        "the target owner link follows the two census links"
    );
    assert_eq!(
        shard.infections[bacteria].stream[target_record], 0xCEE0_D061_687E_EED3,
        "the fresh stored stream is the sealed literal"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        Some((0, 1)),
        "the fresh schedule is (start 0, generation 1)"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .projected_pending_entries_for_test(),
        vec![(1, 0, 0, 7, 1)],
        "the fresh pending wheel holds exactly (person 1, bacterium 0, start 0, due 7, generation 1)"
    );

    // The target's construction fields drive a real day-one exact-zero
    // retirement. Reacquisition is valid only after that ownership has
    // ended; a positive lingering episode is covered by the rejection
    // tests above and must never be replaced.
    let initial_level = shard.infections[bacteria].level[target_record];
    shard.infections[bacteria].baseline_change[target_record] = -initial_level;
    shard.infections[bacteria].response_multiplier[target_record] = 1.0;
    shard.infections[bacteria].antibiotic_effect[target_record] = 0.0;
    let _progress_report = shard.progress_infections(1, 0xD1A6_0001);
    assert!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .is_none(),
        "the exact-zero transition retires the first episode"
    );
    assert!(
        !shard.acquisition_population.is_infected(bacteria, person),
        "the compact ownership bit is released before reacquisition"
    );

    // The valid day-one reacquisition through the real production writer.
    let replacement_stream = 0xBD1E_67E1_D119_5ACAu64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        replacement_stream,
    )];
    shard.daily_summary.begin_day(false);
    let replacement_report = shard.apply_acquisition_events(1, 0xBEE5_0000);
    assert_eq!(
        replacement_report.infection.events, 1,
        "one post-retirement infection event"
    );
    let replacement_record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the reacquired owner")
        .record as usize;
    assert_eq!(
        shard.infections[bacteria].stream[replacement_record], 0x5AFD_5ED8_A1BE_6D30,
        "the reacquired stored stream is the sealed literal"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        Some((1, 2)),
        "the reacquired schedule is (start 1, generation 2)"
    );
    assert_eq!(
        shard.infections[bacteria].antibiotic_effect[replacement_record].to_bits(),
        0.0f64.to_bits(),
        "the reacquired episode starts with zero antibiotic effect"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .projected_pending_entries_for_test(),
        vec![(1, 0, 0, 7, 1), (1, 0, 1, 8, 2)],
        "the complete pending multiset holds the superseded gen-1 and current gen-2 events"
    );

    // Acquisition is disabled for the measured prefix route at its real
    // post-reacquisition point.
    assert!(
        shard.acquisition_events,
        "observed pre-replacement route state"
    );
    shard.acquisition_events = false;

    // The used control starts drug zero through the real treatment
    // writer; the no-use control makes no treatment write.
    if used {
        let outcome = shard
            .treatments
            .start(person, 0, 1, drug_zero_initial_level);
        assert_eq!(
            outcome,
            TreatmentStartOutcome::Started,
            "the used control starts drug zero"
        );
    }

    // The post-control-window observation point, then exactly one
    // post-control rebuild with its recorded site. No snapshot getter
    // is read while dirty.
    let pre_post_control_total = shard.snapshot_rebuild_sites.constructor_setup
        + shard.snapshot_rebuild_sites.post_control_pre_run
        + shard.snapshot_rebuild_sites.run_entry
        + shard.snapshot_rebuild_sites.per_pass;
    shard.treatments.rebuild_activity_snapshot();
    shard.snapshot_rebuild_sites.post_control_pre_run += 1;
    let target_exposures = shard.treatments.activity_exposures_for_person(person);
    if used {
        assert_eq!(
            target_exposures.len(),
            1,
            "the used snapshot holds exactly the target drug-zero exposure"
        );
        assert_eq!(target_exposures[0].drug, 0);
        assert_eq!(
            target_exposures[0].level.to_bits(),
            drug_zero_initial_level.to_bits()
        );
    } else {
        assert!(
            target_exposures.is_empty(),
            "the no-use snapshot holds no target exposure"
        );
    }
    // The sealed unrelated durations are control-neutral: each census
    // record ages exactly one day per progression day.
    for &(census_person, census_bacterium) in &census {
        let record = shard
            .person_infections
            .find_bacteria(census_person, census_bacterium)
            .expect("each census record has an owner")
            .record as usize;
        let baseline_duration =
            u64::from(shard.infections[census_bacterium].clearance_duration_days[record]);
        let expected_pre_run = if census_bacterium == 8 { 11 } else { 7 };
        assert_eq!(
            baseline_duration, expected_pre_run,
            "the sealed pre-run clearance duration for person {census_person} bacterium {census_bacterium}"
        );
    }
    let result_before_run = shard
        .post_infection_evaluations
        .result_for_test(person, bacteria);
    assert_eq!(
        result_before_run,
        Some(-1),
        "the pre-prefix result is pending"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .projected_pending_entries_for_test(),
        vec![(1, 0, 0, 7, 1), (1, 0, 1, 8, 2)],
        "the pre-prefix pending multiset holds the superseded gen-1 and current gen-2 events"
    );

    // Exactly one continuous production worker run for the prefix.
    let report = shard.run(GenotypeEpochRunConfig {
        passes: prefix,
        epoch_start: 7,
        seed: 0x1234_5678,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 0,
    });
    assert_eq!(
        report.completed_passes, prefix,
        "the prefix completes every pass"
    );
    let counters = (
        report.post_infection_evaluations,
        report.post_infection_drug_used,
    );

    // Post-prefix state: pending, result, counters, and the site
    // distribution.
    let pending_after = shard
        .post_infection_evaluations
        .projected_pending_entries_for_test();
    let result_after = shard
        .post_infection_evaluations
        .result_for_test(person, bacteria);
    match prefix {
        1 => {
            assert_eq!(
                pending_after,
                vec![(1, 0, 1, 8, 2)],
                "prefix 1 leaves only the current gen-2 event"
            );
            assert_eq!(result_after, Some(-1), "prefix 1 keeps the result pending");
            assert_eq!(counters, (0, 0), "prefix 1 has zero evaluations");
        }
        2 => {
            assert!(
                pending_after.is_empty(),
                "prefix 2 drains the pending wheel"
            );
            assert_eq!(counters, if used { (1, 1) } else { (1, 0) });
            assert_eq!(result_after, Some(if used { 1 } else { 0 }));
        }
        3 => {
            assert!(
                pending_after.is_empty(),
                "prefix 3 keeps the pending wheel drained"
            );
            assert_eq!(counters, if used { (1, 1) } else { (1, 0) });
            assert_eq!(result_after, Some(if used { 1 } else { 0 }));
        }
        _ => unreachable!("prefix is one of 1, 2, or 3"),
    }
    for &(census_person, census_bacterium) in &census {
        let record = shard
            .person_infections
            .find_bacteria(census_person, census_bacterium)
            .expect("each census record has an owner")
            .record as usize;
        let expected_post_run = (if census_bacterium == 8 { 11 } else { 7 }) + prefix as u64;
        assert_eq!(
            u64::from(shard.infections[census_bacterium].clearance_duration_days[record]),
            expected_post_run,
            "the sealed post-run clearance duration for person {census_person} bacterium {census_bacterium}"
        );
    }

    // The rebuild-site distribution: constructor 1, post-control 1,
    // run-entry 1, per-pass P, total P+3, post-control-window delta P+2.
    let sites = shard.snapshot_rebuild_sites;
    assert_eq!(sites.constructor_setup, 1);
    assert_eq!(sites.post_control_pre_run, 1);
    assert_eq!(sites.run_entry, 1);
    assert_eq!(
        sites.per_pass as usize, prefix,
        "exactly one rebuild per pass"
    );
    let total =
        sites.constructor_setup + sites.post_control_pre_run + sites.run_entry + sites.per_pass;
    assert_eq!(
        total as usize,
        prefix + 3,
        "the total rebuild count is P + 3"
    );
    let delta = total - pre_post_control_total;
    assert_eq!(
        delta as usize,
        prefix + 2,
        "the post-control-window delta is P + 2"
    );
    shard.post_infection_evaluations.assert_invariants();
    counters
}

/// A valid day-zero event belongs to an episode that retires at exact
/// zero before reacquisition on day one. Rebuild the fixture for each
/// combination of no-use/used and run lengths 1/2/3. The differences
/// between worker totals must show that `GenotypeShard::run` evaluated
/// and counted the event exactly once.
#[test]
fn day_zero_retirement_and_reacquisition_evaluate_once_through_worker_counters() {
    let mut aggregates = Vec::new();
    for (used, prefix) in [
        (false, 1usize),
        (false, 2),
        (false, 3),
        (true, 1),
        (true, 2),
        (true, 3),
    ] {
        aggregates.push((used, prefix, replacement_worker_prefix_case(used, prefix)));
    }
    // The exact daily counter deltas come only from the three
    // independent prefix aggregates of each control, with checked
    // subtraction.
    for used in [false, true] {
        let counters_for = |prefix: usize| {
            aggregates
                .iter()
                .find(|&&(case_used, case_prefix, _)| case_used == used && case_prefix == prefix)
                .expect("every control/prefix aggregate exists")
                .2
        };
        let day7 = counters_for(1);
        let p2 = counters_for(2);
        let p3 = counters_for(3);
        let day8 = (
            p2.0.checked_sub(day7.0).expect("monotone counters"),
            p2.1.checked_sub(day7.1).expect("monotone counters"),
        );
        let day9 = (
            p3.0.checked_sub(p2.0).expect("monotone counters"),
            p3.1.checked_sub(p2.1).expect("monotone counters"),
        );
        assert_eq!(day7, (0, 0), "day 7 has no evaluation");
        assert_eq!(
            day8,
            if used { (1, 1) } else { (1, 0) },
            "day 8 has exactly one evaluation"
        );
        assert_eq!(day9, (0, 0), "day 9 has no duplicate evaluation or re-arm");
    }
}
