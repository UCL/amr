use super::*;

#[test]
fn lingering_contract_fresh_slot_acquisition_is_unchanged() {
    let (mut shard, program) = route_test_shard(64);
    let bacteria = 0usize;
    shard.acquisition_events = true;
    let (person, context) = (0..shard.people)
        .filter_map(|person| {
            (!shard.acquisition_population.is_infected(bacteria, person)
                && shard
                    .acquisition_program
                    .infection_human_reservoir_probability(bacteria, {
                        let context = shard.acquisition_population.context(person);
                        context.in_hospital
                    })
                    > 0.0)
                .then_some((person, shard.acquisition_population.context(person)))
        })
        .next()
        .expect("an absent eligible pair must exist");
    let human_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, context.in_hospital);
    // Use a fixed stream with a human-gate draw of exactly 0.0. Its
    // stored slab stream 0x1fbaa9d61d94294d differs from both event
    // streams used below. No runtime search is needed.
    assert!(
        human_probability > 0.0,
        "the pinned fresh stream needs a positive human-reservoir probability"
    );
    let stream = 0xcb8c_242b_6a0d_1cd7u64;
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    shard.daily_summary.begin_day(false);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(25_550, 0xA17E_5EED);
    assert_eq!(report.infection.events, 1);
    let record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("one canonical owner must exist")
        .record as usize;
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.level[record],
        program.bacteria_initial_level()[bacteria]
    );
    assert_eq!(
        infection.antibiotic_effect[record], 0.0,
        "a fresh record starts with a zero stored numerator"
    );
    assert_eq!(shard.active_infections_by_person[person], 1);
    assert_eq!(shard.infections[bacteria].len(), 1);
}

#[test]
fn lingering_contract_active_record_blocks_reacquisition() {
    let (mut shard, program) = route_test_shard(64);
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    // Start exactly at INFECTION_EPS in a consistent lingering state.
    // One production progression step must cross the threshold and
    // reactivate the maintained stocks. Writing the final level directly
    // would skip the transition under test.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, 25_551);
    let infection = &mut shard.infections[bacteria];
    infection.baseline_change[journey.record] = 2.0 - INFECTION_EPS;
    shard.progress_infections(25_552, 0xD1A6_0004);
    assert!(
        shard.infections[bacteria].level[journey.record] > INFECTION_EPS,
        "the production up-cross must leave the record active"
    );
    let active_level = shard.infections[bacteria].level[journey.record];
    let old_stream = shard.infections[bacteria].stream[journey.record];
    let old_effect = shard.infections[bacteria].antibiotic_effect[journey.record];
    let (report, _second_stream) = apply_second_event(&mut shard, &journey, 25_553);
    assert_eq!(
        report.infection.events, 1,
        "the event is evaluated, not lost"
    );
    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1, "no replacement record may appear");
    assert_eq!(infection.stream[journey.record], old_stream);
    assert_eq!(infection.level[journey.record], active_level);
    assert_eq!(infection.antibiotic_effect[journey.record], old_effect);
    assert_eq!(shard.active_infections_by_person[journey.person], 1);
}

#[test]
fn lingering_contract_failed_reacquisition_retains_state() {
    // Current-upstream episode ownership: a one-person population makes
    // the owned pair exactly `members[0]` of its (bacteria, context)
    // walk group, so the generation-level block and the full top-level
    // transaction are both pinned without a seed scan.
    let people = 1usize;
    let (mut shard, program) = route_test_shard_with_store_and_config(
        crate::config::reference_inputs_for_test(),
        route_test_config(people),
        true,
        true,
    );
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
    let schedule_after_fresh = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    assert_eq!(
        schedule_after_fresh.map(|(day, _)| day),
        Some(25_550),
        "the fresh acquisition schedules its evaluation from the acquisition day"
    );
    let production_predicate = shard.infection_episode_present_predicate();
    assert!(
        production_predicate(bacteria as u8, journey.person as u32),
        "a lingering record blocks under the corrected ownership predicate"
    );
    // Generation over the identical state: the corrected production
    // predicate and an unconditional block-everything witness must now
    // agree exactly on this one-pair population — the lingering pair is
    // never eligible, so the envelope walk, eligibility, and events are
    // indistinguishable from total blockage.
    let witness_seed = 0xdee7_ca8f_fd89_1630u64;
    let witness_day = 25_552u64;
    let context_idx = shard.acquisition_population.context(journey.person).index();
    let envelope = shard
        .acquisition_envelopes
        .infection(bacteria, context_idx)
        .0;
    assert_eq!(
        envelope, 1.1259782780774507e-7,
        "the exact v1-fast-math fixture infection envelope (logistic(-16.0))"
    );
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
    let block_all = |_: u8, _: u32| true;
    let mut blocked_events = Vec::new();
    let blocked_report = shard.acquisition_population.generate_infection_events(
        &shard.acquisition_program,
        &shard.acquisition_envelopes,
        witness_day,
        witness_seed,
        &mut blocked_events,
        &block_all,
        None,
    );
    drop(production_predicate);
    // The envelope walk is untouched by eligibility: both predicates
    // visit the same pairs in the same order.
    assert_eq!(
        production_report.envelope_candidates, blocked_report.envelope_candidates,
        "the envelope walk must be identical under either predicate"
    );
    assert_eq!(
        production_report.groups_visited,
        blocked_report.groups_visited
    );
    assert_eq!(
        production_report.eligible_candidates, 0,
        "the owned pair has zero eligibility under the production predicate"
    );
    assert_eq!(
        production_report.eligible_candidates, blocked_report.eligible_candidates,
        "production and total blockage are indistinguishable on this population"
    );
    assert_eq!(
        production_report.events, 0,
        "the owned pair never draws, so no event can exist"
    );
    assert_eq!(
        production_events, blocked_events,
        "a blocked owned pair emits nothing and perturbs nothing"
    );
    // Blocked attempt consumed: the record and its stored numerator are
    // retained exactly, with one canonical owner and no re-dating.
    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1);
    assert_eq!(
        shard
            .person_infections
            .find_bacteria(journey.person, bacteria)
            .map(|reference| reference.record as usize),
        Some(journey.record),
        "one canonical owner, still the retained record"
    );
    assert!(
        shard
            .acquisition_population
            .is_infected(bacteria, journey.person),
        "the retained record keeps the presence bit"
    );
    assert_eq!(
        infection.stream[journey.record],
        record_stream_of(journey.fresh_stream)
    );
    assert_eq!(infection.level[journey.record], journey.band_level);
    assert_eq!(
        infection.antibiotic_effect[journey.record], STALE_EFFECT_SENTINEL,
        "a blocked attempt leaves the stored numerator untouched"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria),
        schedule_after_fresh,
        "a blocked attempt must not re-date or invalidate the schedule"
    );

    // Now drive the same one-pair population through the real top-level
    // generation+apply transaction. The cfg(test) envelope projection
    // leaves only this infection group alive, so zero emitted events
    // cannot be confused with an unrelated route.
    let pre_stream = infection.stream[journey.record];
    let pre_any_mask = infection.any_mask[journey.record];
    let pre_majority_mask = infection.majority_mask[journey.record];
    let pre_profile = infection.profile[journey.record];
    let pre_level_bits = infection.level[journey.record].to_bits();
    let pre_effect_bits = infection.antibiotic_effect[journey.record].to_bits();
    let pre_tracker = shard.infection_mechanism_tracker.counts().to_vec();
    let pre_active = shard.active_infections_by_person.clone();
    let pre_active_above_eps = shard.active_above_eps_infections_by_person.clone();
    let pre_active_clinical = shard.active_clinical_infections_by_person.clone();
    // The test-only envelope projection changes the scalar table, not the
    // decomposition bounds cached from the original table. Pin this
    // one-pair proof to the scalar production generator so the zeroed
    // microbiome envelopes are the actual generation authority.
    shard.acquisition_native_postprocess_avx512 = false;
    shard.acquisition_native_traversal_avx512 = false;
    shard.acquisition_decomposition = false;
    shard.acquisition_envelopes = Arc::new(
        shard
            .acquisition_envelopes
            .zeroed_except_infection(bacteria, context_idx),
    );
    let witness_apply_seed = 0xcdfe_40a1_fef9_6574u64;
    assert_eq!(
        witness_apply_seed ^ 0x1319_8A2E_0370_7344,
        witness_seed,
        "the top-level apply seed must reproduce the audited generation key"
    );
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let apply_report = shard.apply_acquisition_events(witness_day, witness_apply_seed);
    assert_eq!(apply_report.infection.groups_visited, 1);
    assert_eq!(apply_report.infection.envelope_candidates, 1);
    assert_eq!(
        apply_report.infection.eligible_candidates, 0,
        "the owned pair is never eligible at the top level either"
    );
    assert_eq!(
        apply_report.infection.events, 0,
        "an owned pair never draws or commits"
    );
    assert_eq!(apply_report.microbiome.events, 0);
    assert_eq!(apply_report.infection_prevented, 0);
    shard.daily_summary.finish_distinct_people();
    let incidence_log = publish_daily_summary(&mut shard, 1);
    let incidence_row = incidence_log
        .row(incidence_log.len() - 1)
        .expect("one committed zero-incidence row");
    assert_eq!(incidence_row.scalar(DailyScalar::NewlyInfectedCount), 0);
    assert_eq!(
        incidence_row.scalar(DailyScalar::InfectionAcquisitionEvents),
        0
    );
    assert_eq!(incidence_row.scalar(DailyScalar::InfectionsPrevented), 0);
    assert!(
        incidence_row
            .by_bacteria(DailyBacteriaCount::NewlyInfected)
            .iter()
            .all(|&count| count == 0),
        "a blocked owned pair commits no bacterium-attributed incidence"
    );
    assert!(
        incidence_row
            .by_bacteria(DailyBacteriaCount::InfectionsPrevented)
            .iter()
            .all(|&count| count == 0),
        "a blocked owned pair is not a prevention"
    );
    assert!(
        incidence_row
            .infection_acquisition_people_by_syndrome()
            .iter()
            .all(|&count| count == 0),
        "a rejected acquisition never enters S82"
    );

    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1);
    assert_eq!(infection.stream[journey.record], pre_stream);
    assert_eq!(infection.any_mask[journey.record], pre_any_mask);
    assert_eq!(infection.majority_mask[journey.record], pre_majority_mask);
    assert_eq!(infection.profile[journey.record], pre_profile);
    assert_eq!(infection.level[journey.record].to_bits(), pre_level_bits);
    assert_eq!(
        infection.antibiotic_effect[journey.record].to_bits(),
        pre_effect_bits
    );
    assert_eq!(shard.infection_mechanism_tracker.counts(), pre_tracker);
    assert_eq!(shard.active_infections_by_person, pre_active);
    assert_eq!(
        shard.active_above_eps_infections_by_person,
        pre_active_above_eps
    );
    assert_eq!(
        shard.active_clinical_infections_by_person,
        pre_active_clinical
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria),
        schedule_after_fresh,
        "top-level failure leaves the original schedule byte-for-byte stable"
    );
}

#[test]
fn lingering_contract_forced_reacquisition_is_rejected_without_mutation() {
    // Current-upstream episode ownership: a forced infection event on a
    // below-threshold positive episode is rejected at the writer's
    // classification recheck — before genotype sampling, before the
    // prevention gate — leaving every record, counter, tracker, and
    // schedule byte-for-byte unchanged.
    let (mut shard, program) = route_test_shard(64);
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let symptomatic_people_before = shard.symptomatic_people;
    let old_any_mask = shard.infections[bacteria].any_mask[journey.record];
    let old_majority_mask = shard.infections[bacteria].majority_mask[journey.record];
    let old_profile = shard.infections[bacteria].profile[journey.record];
    let schedule_before = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    let profile_counts_before = shard
        .infection_genotypes
        .active_and_retained_counts(bacteria, old_profile);
    let tracker_before = shard.infection_mechanism_tracker.counts().to_vec();
    // The donor index is level-agnostic: the lingering record's mask is
    // still indexed; the HGT phase predicate (strictly above
    // INFECTION_EPS) is what excludes the band contribution.
    if let Some(index) = shard.hgt_donor_index.as_ref() {
        for mechanism in 0..program.mechanism_count() {
            if let Some(plane) = index.plane_of(bacteria, mechanism) {
                assert_eq!(
                    index.infection_source_has(plane, journey.person),
                    old_any_mask & (1u64 << mechanism) != 0,
                    "pre-rejection donor membership at mechanism {mechanism}"
                );
            }
        }
    }
    let (report, _second_stream) = apply_second_event(&mut shard, &journey, 25_551);
    assert_eq!(
        report.infection.events, 1,
        "the forced event is evaluated, not lost"
    );
    assert_eq!(
        report.infection_prevented, 0,
        "an owned pair never reaches the prevention gate"
    );
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.len(),
        1,
        "exactly one record: the owned episode is retained"
    );
    let retained = shard
        .person_infections
        .find_bacteria(journey.person, bacteria)
        .expect("one canonical owner must survive the rejection")
        .record as usize;
    assert_eq!(
        retained, journey.record,
        "the retained record is the same record"
    );
    assert_eq!(
        infection.person_link[retained],
        shard
            .person_infections
            .find_bacteria(journey.person, bacteria)
            .map(|reference| reference.link)
            .expect("owner link"),
        "the slab back-link and the owner index agree"
    );
    assert_eq!(
        infection.stream[retained],
        record_stream_of(journey.fresh_stream),
        "the retained record keeps its original dating"
    );
    assert_eq!(
        infection.level[retained], journey.band_level,
        "the retained record keeps its band level"
    );
    assert_eq!(
        infection.antibiotic_effect[retained], STALE_EFFECT_SENTINEL,
        "the stored numerator is never destroyed by a rejected event"
    );
    assert_eq!(infection.any_mask[retained], old_any_mask);
    assert_eq!(infection.majority_mask[retained], old_majority_mask);
    assert_eq!(infection.profile[retained], old_profile);
    assert_eq!(
        shard
            .infection_genotypes
            .active_and_retained_counts(bacteria, old_profile),
        profile_counts_before,
        "no genotype reference moves"
    );
    let schedule_after = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    assert_eq!(
        schedule_after, schedule_before,
        "a rejected event never re-dates the post-infection schedule"
    );
    assert_eq!(
        shard.active_infections_by_person[journey.person], 1,
        "physical occupancy is retained"
    );
    assert_eq!(
        shard.active_above_eps_infections_by_person[journey.person], 0,
        "a band record is not clinically active"
    );
    assert_eq!(
        shard.active_clinical_infections_by_person[journey.person], 0,
        "no active clinical infection appears"
    );
    assert!(
        shard.active_syndromes_for_person(journey.person).is_empty(),
        "the band record contributes no treatment syndrome"
    );
    assert_eq!(shard.symptomatic_infections_by_person[journey.person], 0);
    assert_eq!(
        shard.symptomatic_people, symptomatic_people_before,
        "rejection must not perturb unrelated symptomatic people"
    );
    assert_eq!(shard.symptomatic_records_by_bacteria[bacteria], 0);
    assert_eq!(
        shard.infection_mechanism_tracker.counts(),
        tracker_before,
        "the mechanism tracker reflects only the retained mask"
    );
    // The HGT donor index is untouched: the retained record keeps its
    // mask membership (union == infection source for this non-carrier
    // pair).
    if let Some(index) = shard.hgt_donor_index.as_ref() {
        for mechanism in 0..program.mechanism_count() {
            if let Some(plane) = index.plane_of(bacteria, mechanism) {
                let expected = old_any_mask & (1u64 << mechanism) != 0;
                assert_eq!(
                    index.infection_source_has(plane, journey.person),
                    expected,
                    "post-rejection donor membership at mechanism {mechanism}"
                );
                assert_eq!(
                    index.union_has(plane, journey.person),
                    expected,
                    "non-carrier union membership tracks the infection mask at mechanism {mechanism}"
                );
            }
        }
    }
}

#[cfg(feature = "v3-b17-mode-observer")]
#[test]
fn b17_observer_production_route_is_flow_on_t_stock_on_t_plus_one() {
    const PEOPLE: usize = 1;
    const DAY: u64 = 0;
    let (mut shard, program) =
        route_test_shard_with_local_persistence(PEOPLE, FORCED_PERSISTENCE_PARAMS);
    reset_route_test_state(
        &mut shard,
        PEOPLE,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.acquisition_events = true;

    let target = crate::engine_v3::b17_mode_observer::b17_mode_target_pair(
        program.bacteria_count(),
        program.drug_count(),
    );
    assert_eq!(
        shard
            .testing_program
            .serious_marker_drug_index(target.bacteria),
        Some(target.drug),
        "the Spn testing marker must be the penG target lane"
    );
    let host_mask = program.host_eligible_mechanism_mask(target.bacteria);
    let serious_mask = (0..program.mechanism_count())
        .find_map(|mechanism| {
            let mask = 1u64 << mechanism;
            let raw = program.canonical_microbiome_resistance(target.bacteria, target.drug, mask)
                * program.max_resistance_level();
            (host_mask & mask != 0
                && crate::engine_v3::b17_mode_observer::b17_serious_marker_positive(raw))
            .then_some(mask)
        })
        .expect("Spn needs one host-eligible serious penG marker profile");

    let context = AcquisitionPersonContext::new(Region::Asia as usize, 2, false);
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![context],
        vec![0.0],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    shard.region_living_by_person = vec![Region::Asia as u8];
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xB170_5EED_0000_0001,
        retention_key: 0xB170_5EED_0000_0001,
    };
    // SAFETY: this single test thread owns worker zero and completes the
    // entire exchange phase before sampling.
    unsafe {
        shard.profile_exchange.synchronize_worker(
            0,
            [ProfileObservation {
                region: context.region,
                bacteria: target.bacteria as u8,
                hospital: context.in_hospital,
                mask: serious_mask,
            }],
            1.0,
            1.0,
            phase,
        );
    }
    let human_probability = shard
        .acquisition_program
        .infection_human_reservoir_probability(target.bacteria, context.in_hospital);
    let stream = (0u64..4_096)
        .find(|&stream| unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability)
        .expect("Spn needs a bounded human-reservoir stream");
    let event = AcquisitionEvent::new_for_test(0, target.bacteria as u8, context, stream);
    let (sampled_any, sampled_majority, _) =
        shard.sample_infection_acquisition_masks(event, context, DAY);
    assert_eq!(
        (sampled_any, sampled_majority),
        (serious_mask, serious_mask)
    );

    let exchange = enable_route_test_b17_observer(&mut shard, 2);
    let target_pair = target.bacteria * program.drug_count() + target.drug;
    shard.daily_summary.begin_day(false);
    shard.capture_b17_mode_pre_rule_stock(0);
    shard.capture_pre_rule_calibration_snapshot();
    let full_s63_day_0 = shard.infection_summary.positive_by_pair[target_pair];
    assert_eq!(full_s63_day_0, 0);
    shard.forced_microbiome_events_for_test.clear();
    shard.forced_infection_events_for_test = vec![event];
    shard.treatments.rebuild_activity_snapshot();
    let accepted = shard.apply_acquisition_events(DAY, 0xB170_5EED);
    assert_eq!(accepted.infection.events, 1);
    assert_eq!(accepted.infection_prevented, 0);
    assert_eq!(shard.infections[target.bacteria].len(), 1);
    let profile = shard.infections[target.bacteria].profile[0];
    let raw = shard.infection_genotypes.profile(target.bacteria, profile)[target.drug];
    assert!(s63_marker_lane_positive(
        shard.infections[target.bacteria].level[0],
        raw
    ));
    shard.b17_mode_observer.finish_day(0);

    shard.daily_summary.begin_day(false);
    shard.capture_b17_mode_pre_rule_stock(1);
    shard.capture_pre_rule_calibration_snapshot();
    let full_s63_day_1 = shard.infection_summary.positive_by_pair[target_pair];
    assert_eq!(full_s63_day_1, 1);
    shard.forced_infection_events_for_test = vec![event];
    let blocked_active_pair = shard.apply_acquisition_events(1, 0xB170_5EED);
    assert_eq!(blocked_active_pair.infection.events, 1);
    assert_eq!(blocked_active_pair.infection_prevented, 0);
    assert_eq!(shard.infections[target.bacteria].len(), 1);
    shard.b17_mode_observer.finish_day(1);

    let report = exchange.finish(2);
    let global_stock = report.stock_for_test(0);
    assert_eq!(
        global_stock.full_horizon_sum,
        full_s63_day_0 + full_s63_day_1
    );
    assert_eq!(global_stock.first_positive_day, Some(1));
    assert_eq!(global_stock.terminal, full_s63_day_1);
    let asia_stock = report.stock_for_test(Region::Asia as usize + 1);
    assert_eq!(asia_stock.full_horizon_sum, 1);
    for region in 0..B17_MODE_OBSERVER_REGION_COUNT {
        if region != Region::Asia as usize {
            assert_eq!(report.stock_for_test(region + 1).full_horizon_sum, 0);
        }
    }
    assert_eq!(report.b17_eligible_for_test().full_horizon_sum, 1);
    assert_eq!(report.b17_serious_for_test().full_horizon_sum, 1);
    assert_eq!(report.b17_serious_for_test().first_positive_day, Some(0));
    assert_eq!(report.b17_serious_for_test().terminal, 0);
}

/// EQ-01 C1 witness: one forced production-path acquisition carrying a
/// genuinely stored marker-drug-resistant profile, driven through
/// identification and a completed AST panel by the real result-due
/// path. MDR-TB with stored rifampicin resistance must be excluded from
/// both B17 serious-resistance counts, the completed-AST serious flag,
/// the serious person plane and the care admission term it feeds
/// (upstream 95c9a516: rifampicin resistance is part of the definition
/// of MDR-TB), while the eligible-organism control keeps all of them.
/// No observed flag, count or context is assigned by hand: production
/// code sets them from the stored genotype.
#[test]
fn mdr_tb_serious_marker_exclusion_production_witness() {
    const DAY: u64 = 25_550;
    for (name, drug, expect_serious) in [
        ("mdr_mycobacterium_tuberculosis", "rifampicin", false),
        ("escherichia_coli", "meropenem", true),
    ] {
        let (mut shard, program) =
            route_test_shard_with_local_persistence(1, FORCED_PERSISTENCE_PARAMS);
        reset_route_test_state(
            &mut shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        reset_route_test_care(&mut shard, 1);
        shard.acquisition_events = true;
        let bacteria = route_test_bacteria_idx(name);
        let drug_idx = DRUG_SHORT_NAMES
            .iter()
            .position(|&d| d == drug)
            .expect("marker drug is on the canonical roster");
        assert_eq!(
            shard
                .testing_program
                .serious_marker_drug_index(bacteria)
                .is_some(),
            expect_serious,
            "{name} marker eligibility must match the settled exclusion"
        );
        let host_mask = program.host_eligible_mechanism_mask(bacteria);
        let mask = (0..program.mechanism_count())
            .find_map(|mechanism| {
                let candidate = 1u64 << mechanism;
                (host_mask & candidate != 0
                    && current_v1_bounded_resistance(
                        program.canonical_microbiome_resistance(bacteria, drug_idx, candidate)
                            * program.max_resistance_level(),
                    ) > INFECTION_EPS)
                    .then_some(candidate)
            })
            .expect("fixture requires one host-eligible marker-resistant profile");
        let context = AcquisitionPersonContext::new(Region::Asia as usize, 2, false);
        shard.acquisition_population = AcquisitionPopulation::new(
            0,
            vec![context],
            vec![0.0],
            program.bacteria_count(),
            &shard.acquisition_envelopes,
        );
        shard.region_living_by_person = vec![Region::Asia as u8];
        shard.age_days_at_anchor_by_person = vec![10_000];
        shard.age_anchor_day = None;
        let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
            fresh_seed: 0xB17C_1EED_0000_0001,
            retention_key: 0xB17C_1EED_0000_0001,
        };
        // SAFETY: this single test thread owns worker zero and completes
        // the entire exchange phase before sampling.
        unsafe {
            shard.profile_exchange.synchronize_worker(
                0,
                [ProfileObservation {
                    region: context.region,
                    bacteria: bacteria as u8,
                    hospital: context.in_hospital,
                    mask,
                }],
                1.0,
                1.0,
                phase,
            );
        }
        let human_probability = shard
            .acquisition_program
            .infection_human_reservoir_probability(bacteria, context.in_hospital);
        assert!(
            human_probability > 0.0,
            "{name} needs a positive human-reservoir probability"
        );
        let stream = (0u64..4_096)
            .find(|&stream| {
                unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability
            })
            .expect("a bounded human-reservoir stream must exist");
        let event = AcquisitionEvent::new_for_test(0, bacteria as u8, context, stream);
        let (sampled_any, sampled_majority, _) =
            shard.sample_infection_acquisition_masks(event, context, DAY);
        assert_eq!(
            (sampled_any, sampled_majority),
            (mask, mask),
            "{name} fixture must sample the forced marker-resistant profile"
        );
        shard.daily_summary.begin_day(true);
        shard.forced_microbiome_events_for_test.clear();
        shard.forced_infection_events_for_test = vec![event];
        shard.treatments.rebuild_activity_snapshot();
        let accepted = shard.apply_acquisition_events(DAY, 0xB17C_1EED);
        assert_eq!(
            accepted.infection.events, 1,
            "{name} acquisition must apply"
        );
        assert_eq!(shard.infections[bacteria].len(), 1);
        let stored_profile = shard.infections[bacteria].profile[0];
        assert!(
            current_v1_bounded_resistance(
                shard.infection_genotypes.profile(bacteria, stored_profile)[drug_idx]
            ) > INFECTION_EPS,
            "{name} acquisition must carry genuinely stored marker-drug resistance"
        );
        shard.daily_summary.finish_distinct_people();
        let log = publish_daily_summary(&mut shard, 0);
        let row = log.row(0).expect("one committed acquisition row");
        assert_eq!(
            row.infection_acquisition_people_with_any_r_count(),
            1,
            "{name} any-R acquisition must still count"
        );
        assert_eq!(
            row.infection_acquisition_people_serious_r_marker_eligible_count(),
            u64::from(expect_serious),
            "{name} B17 marker-eligible count"
        );
        assert_eq!(
            row.infection_acquisition_people_with_serious_r_count(),
            u64::from(expect_serious),
            "{name} B17 serious-R count"
        );

        // Identify the acquired record and complete its AST panel through
        // the real result-due path.
        let slot = shard.diagnostics.allocate();
        shard.infections[bacteria].diagnostic_slot[0] = slot;
        shard.identified_infections_by_person[0] = 1;
        shard.identified_records_by_bacteria[bacteria] = 1;
        shard.daily_summary_exchange.increment_testing_stock(
            0,
            DailyTestingField::IdentifiedInfections,
            bacteria,
        );
        let sample = shard.infections[bacteria].profile[0];
        shard.infection_genotypes.retain_profile(bacteria, sample);
        shard.diagnostics.order_ast(slot, 25_550, sample);
        let mut day = DAY;
        while !shard.testing_program.result_due(25_550, day) {
            day += 1;
        }
        assert!(shard.testing_program.daily_rates(day).resistance_available);
        shard.immune_clearance = false;
        shard.steady_state_clearance_replacement = false;
        shard.clinical_progression = false;
        shard.seed_infection_context_stocks();
        shard.daily_summary.begin_day(true);
        let progress = shard.progress_infections(day, 0xA57_5EED);
        assert_eq!(
            progress.resistance_results, 1,
            "{name} AST must complete once"
        );

        let flags = shard.infections[bacteria].clinical_flags[0];
        assert!(
            flags & INFECTION_RESISTANCE_RESULT_READY != 0,
            "{name} completed result must be published"
        );
        assert_eq!(
            flags & INFECTION_SERIOUS_RESISTANCE != 0,
            expect_serious,
            "{name} completed-AST serious flag"
        );
        assert_eq!(
            shard.serious_resistance_infections_by_person[0] != 0,
            expect_serious,
            "{name} serious-resistance person plane"
        );

        // The care admission context read used by production
        // (synchronize_care_contexts) and the log-odds term it gates.
        let admission_context = crate::engine_v3::care::CareAdmissionContext {
            region_living: shard.region_living_by_person[0],
            has_sepsis: shard.sepsis_infections_by_person[0] != 0,
            has_severe_symptomatic_infection: shard.severe_symptomatic_infections_by_person[0] != 0,
            has_serious_resistance: shard.serious_resistance_infections_by_person[0] != 0,
        };
        let age_days = shard.age_days_at_anchor_by_person[0].max(0) as u32;
        let p_seen = shard
            .care_program
            .admission_probability(age_days, admission_context);
        let p_without = shard.care_program.admission_probability(
            age_days,
            crate::engine_v3::care::CareAdmissionContext {
                has_serious_resistance: false,
                ..admission_context
            },
        );
        let p_forced = shard.care_program.admission_probability(
            age_days,
            crate::engine_v3::care::CareAdmissionContext {
                has_serious_resistance: true,
                ..admission_context
            },
        );
        assert!(
            p_forced > p_without,
            "the serious-resistance admission term must be real"
        );
        assert_eq!(
            p_seen > p_without,
            expect_serious,
            "{name} admission-term contribution"
        );
    }
}

#[test]
fn acquisition_context_outputs_route_and_publish_exactly() {
    const PEOPLE: usize = 12;
    const DAY: u64 = 0;
    let (mut shard, program) =
        route_test_shard_with_local_persistence(PEOPLE, FORCED_PERSISTENCE_PARAMS);
    reset_route_test_state(
        &mut shard,
        PEOPLE,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.acquisition_events = true;

    let has_any_resistance = |bacteria: usize, mask: u64| {
        (0..program.drug_count()).any(|drug| {
            current_v1_bounded_resistance(
                program.canonical_microbiome_resistance(bacteria, drug, mask)
                    * program.max_resistance_level(),
            ) > 0.0
        })
    };
    let serious_case = (0..program.bacteria_count())
        .find_map(|bacteria| {
            let marker = shard.testing_program.serious_marker_drug_index(bacteria)?;
            if shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, false)
                <= 0.0
                || shard
                    .acquisition_program
                    .infection_human_reservoir_probability(bacteria, true)
                    <= 0.0
            {
                return None;
            }
            let host = program.host_eligible_mechanism_mask(bacteria);
            (0..program.mechanism_count()).find_map(|mechanism| {
                let mask = 1u64 << mechanism;
                (host & mask != 0
                    && current_v1_bounded_resistance(
                        program.canonical_microbiome_resistance(bacteria, marker, mask)
                            * program.max_resistance_level(),
                    ) > INFECTION_EPS)
                    .then_some((bacteria, mask))
            })
        })
        .expect("fixture requires one marker-eligible serious-R acquisition profile");
    assert!(
        (0..program.bacteria_count()).all(|bacteria| {
            let marker = shard.testing_program.serious_marker_drug_index(bacteria);
            if BACTERIA_LIST[bacteria] == "mdr_mycobacterium_tuberculosis" {
                marker.is_none()
            } else {
                marker.is_some()
            }
        }),
        "the current catalogue assigns every bacterium except MDR-TB a serious-R marker"
    );
    let non_serious_any_r_case = (0..program.bacteria_count())
        .find_map(|bacteria| {
            if bacteria == serious_case.0 {
                return None;
            }
            let marker = shard.testing_program.serious_marker_drug_index(bacteria)?;
            if shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, false)
                <= 0.0
                || shard
                    .acquisition_program
                    .infection_human_reservoir_probability(bacteria, true)
                    <= 0.0
            {
                return None;
            }
            let host = program.host_eligible_mechanism_mask(bacteria);
            (0..program.mechanism_count()).find_map(|mechanism| {
                let mask = 1u64 << mechanism;
                (host & mask != 0
                    && has_any_resistance(bacteria, mask)
                    && current_v1_bounded_resistance(
                        program.canonical_microbiome_resistance(bacteria, marker, mask)
                            * program.max_resistance_level(),
                    ) <= INFECTION_EPS)
                    .then_some((bacteria, mask))
            })
        })
        .expect("fixture requires one any-R but non-serious acquisition profile");
    let (serious_bacteria, serious_mask) = serious_case;
    let (non_serious_bacteria, non_serious_any_r_mask) = non_serious_any_r_case;
    assert!(!has_any_resistance(serious_bacteria, 0));
    assert!(has_any_resistance(serious_bacteria, serious_mask));
    assert!(has_any_resistance(
        non_serious_bacteria,
        non_serious_any_r_mask
    ));

    // Each effective acquisition region occurs once in each setting.
    // Home regions are the opposite region, and exact boundary ages are
    // repeated across settings. The first person receives a second
    // bacterium so distinct-person B17 and event-multiplicity rows diverge.
    let ages = [
        1_825i32, 1_826, 23_740, 23_741, 5_000, 30_000, 1_825, 1_826, 23_740, 23_741, 5_000, 30_000,
    ];
    let home_regions = (0..PEOPLE)
        .map(|person| ((person % V1_OUTPUT_REGION_COUNT + 3) % V1_OUTPUT_REGION_COUNT) as u8)
        .collect::<Vec<_>>();
    let contexts = (0..PEOPLE)
        .map(|person| {
            AcquisitionPersonContext::from_person_values(
                (person % V1_OUTPUT_REGION_COUNT) as u8,
                home_regions[person],
                ages[person],
                person >= V1_OUTPUT_REGION_COUNT,
            )
        })
        .collect::<Vec<_>>();
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        contexts.clone(),
        vec![0.0; PEOPLE],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    shard.region_living_by_person = home_regions.clone();
    shard.age_days_at_anchor_by_person = ages.iter().map(|age| age - 1).collect();
    shard.age_anchor_day = None;

    let mut cases = Vec::with_capacity(PEOPLE + 1);
    for person in 0..PEOPLE {
        let (bacteria, mask) = match person % 3 {
            0 => (serious_bacteria, 0),
            1 => (non_serious_bacteria, non_serious_any_r_mask),
            2 => (serious_bacteria, serious_mask),
            _ => unreachable!(),
        };
        cases.push((person, bacteria, mask, person % 2 == 0));
    }
    cases.push((0, non_serious_bacteria, non_serious_any_r_mask, false));
    assert_eq!(cases.len(), PEOPLE + 1);
    assert_ne!(
        serious_bacteria, non_serious_bacteria,
        "the repeated-person control must occupy a different reservoir bacterium slot"
    );
    let case_label = |case_idx: usize| match case_idx {
        PEOPLE => "repeated-person-any-r-non-serious",
        _ if case_idx % 3 == 0 => "susceptible",
        _ if case_idx % 3 == 1 => "any-r-non-serious",
        _ => "serious-r",
    };
    let mut fixture_slots = Vec::with_capacity(cases.len());
    for (case_idx, &(person, bacteria, mask, _)) in cases.iter().enumerate() {
        let context = contexts[person];
        let reservoir_slot = ((context.region as usize * 2 + usize::from(context.in_hospital))
            * program.bacteria_count())
            + bacteria;
        assert!(
            fixture_slots
                .iter()
                .all(|&(prior_slot, _, _)| prior_slot != reservoir_slot),
            "fixture {} collides with another deterministic reservoir slot: \
             bacterium {bacteria}, region {}, hospital {}, slot {reservoir_slot}, mask {mask:#x}",
            case_label(case_idx),
            context.region,
            context.in_hospital
        );
        let marker = shard
            .testing_program
            .serious_marker_drug_index(bacteria)
            .expect("fixture cases always select a marker-eligible bacterium");
        let serious_r = current_v1_bounded_resistance(
            program.canonical_microbiome_resistance(bacteria, marker, mask)
                * program.max_resistance_level(),
        ) > INFECTION_EPS;
        match case_label(case_idx) {
            "susceptible" => {
                assert_eq!(bacteria, serious_bacteria);
                assert_eq!(mask, 0);
                assert!(!has_any_resistance(bacteria, mask));
                assert!(!serious_r);
            }
            "any-r-non-serious" | "repeated-person-any-r-non-serious" => {
                assert_eq!(bacteria, non_serious_bacteria);
                assert_eq!(mask, non_serious_any_r_mask);
                assert!(has_any_resistance(bacteria, mask));
                assert!(!serious_r);
            }
            "serious-r" => {
                assert_eq!(bacteria, serious_bacteria);
                assert_eq!(mask, serious_mask);
                assert!(has_any_resistance(bacteria, mask));
                assert!(serious_r);
            }
            _ => unreachable!(),
        }
        fixture_slots.push((reservoir_slot, mask, case_idx));
    }

    for &(person, bacteria, _, preexisting_carrier) in &cases {
        if preexisting_carrier {
            insert_route_test_microbiome(&mut shard, &program, person, bacteria, 0);
            shard
                .acquisition_population
                .set_microbiome(bacteria, person, true);
        }
    }
    let observations = cases
        .iter()
        .map(|&(person, bacteria, mask, _)| ProfileObservation {
            region: contexts[person].region,
            bacteria: bacteria as u8,
            hospital: contexts[person].in_hospital,
            mask,
        })
        .collect::<Vec<_>>();
    let phase = crate::engine_v3::profile_reservoir::ProfileExchangePhase {
        fresh_seed: 0xA941_5EED_0000_0001,
        retention_key: 0xA941_5EED_0000_0001,
    };
    // SAFETY: this single test thread is the unique owner of worker zero
    // and completes the whole exchange phase before any sampling.
    unsafe {
        shard
            .profile_exchange
            .synchronize_worker(0, observations, 1.0, 1.0, phase);
    }

    shard.forced_microbiome_events_for_test.clear();
    shard.forced_infection_events_for_test = cases
        .iter()
        .enumerate()
        .map(|(case_idx, &(person, bacteria, expected_mask, _))| {
            let context = contexts[person];
            let human_probability = shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, context.in_hospital);
            let stream = (0u64..4_096)
                .find(|&stream| {
                    unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability
                })
                .expect("a bounded human-reservoir stream must exist");
            let event =
                AcquisitionEvent::new_for_test(person as u32, bacteria as u8, context, stream);
            let (any_mask, majority_mask, _) =
                shard.sample_infection_acquisition_masks(event, context, DAY);
            assert_eq!(
                any_mask,
                expected_mask,
                "incoming any-mask fixture {} for person {person}, bacterium {bacteria}, \
                 region {}, hospital {}, mask {expected_mask:#x}",
                case_label(case_idx),
                context.region,
                context.in_hospital
            );
            assert_eq!(
                majority_mask,
                expected_mask,
                "incoming majority-mask fixture {} for person {person}, bacterium {bacteria}, \
                 region {}, hospital {}, mask {expected_mask:#x}",
                case_label(case_idx),
                context.region,
                context.in_hospital
            );
            event
        })
        .collect();
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(DAY, 0xA17E_5EED);
    assert_eq!(report.infection.events as usize, cases.len());
    assert_eq!(report.infection_prevented, 0);
    shard.daily_summary.finish_distinct_people();
    let log = publish_daily_summary(&mut shard, DAY);
    let row = log.row(0).expect("one committed acquisition-context row");

    let bacteria_count = program.bacteria_count();
    let mut any_r_people = vec![false; PEOPLE];
    let mut serious_r_people = vec![false; PEOPLE];
    let mut marker_eligible_people = vec![false; PEOPLE];
    let mut preexisting_carrier = vec![0u64; bacteria_count];
    let mut preexisting_non_carrier = vec![0u64; bacteria_count];
    let mut any_r_preexisting_carrier = vec![0u64; bacteria_count];
    let mut any_r_preexisting_non_carrier = vec![0u64; bacteria_count];
    let mut carrier_at_acquisition = vec![0u64; bacteria_count];
    let mut non_carrier_at_acquisition = vec![0u64; bacteria_count];
    let mut under_5 = vec![0u64; bacteria_count];
    let mut over_65 = vec![0u64; bacteria_count];
    let mut any_r_hospital = vec![0u64; bacteria_count];
    let mut any_r_community = vec![0u64; bacteria_count];
    let mut home_plane = vec![0u64; bacteria_count * V1_OUTPUT_REGION_COUNT];
    let mut hospital_plane = vec![0u64; bacteria_count * V1_OUTPUT_REGION_COUNT];
    for &(person, bacteria, mask, was_carrier) in &cases {
        let marker = shard.testing_program.serious_marker_drug_index(bacteria);
        let any_r = has_any_resistance(bacteria, mask);
        let serious_r = marker.is_some_and(|drug| {
            current_v1_bounded_resistance(
                program.canonical_microbiome_resistance(bacteria, drug, mask)
                    * program.max_resistance_level(),
            ) > INFECTION_EPS
        });
        any_r_people[person] |= any_r;
        serious_r_people[person] |= serious_r;
        marker_eligible_people[person] |= marker.is_some();
        if was_carrier {
            preexisting_carrier[bacteria] += 1;
            any_r_preexisting_carrier[bacteria] += u64::from(any_r);
            carrier_at_acquisition[bacteria] += 1;
        } else {
            preexisting_non_carrier[bacteria] += 1;
            any_r_preexisting_non_carrier[bacteria] += u64::from(any_r);
            non_carrier_at_acquisition[bacteria] += 1;
        }
        under_5[bacteria] += u64::from(ages[person] < 1_826);
        over_65[bacteria] += u64::from(ages[person] >= 23_741);
        home_plane[bacteria * V1_OUTPUT_REGION_COUNT + home_regions[person] as usize] += 1;
        if contexts[person].in_hospital {
            hospital_plane[bacteria * V1_OUTPUT_REGION_COUNT + contexts[person].region as usize] +=
                1;
            any_r_hospital[bacteria] += u64::from(any_r);
        } else {
            any_r_community[bacteria] += u64::from(any_r);
        }
    }

    assert_eq!(row.scalar(DailyScalar::InfectionAcquisitionEvents), 13);
    assert_eq!(row.scalar(DailyScalar::NewlyInfectedCount), 12);
    assert_eq!(
        row.infection_acquisition_people_with_any_r_count(),
        any_r_people.into_iter().map(u64::from).sum::<u64>()
    );
    assert_eq!(
        row.infection_acquisition_people_with_serious_r_count(),
        serious_r_people.into_iter().map(u64::from).sum::<u64>()
    );
    assert_eq!(
        row.infection_acquisition_people_serious_r_marker_eligible_count(),
        marker_eligible_people
            .into_iter()
            .map(u64::from)
            .sum::<u64>()
    );
    assert_eq!(
        row.infection_acquisition_events_in_preexisting_carriers_by_bacteria(),
        preexisting_carrier
    );
    assert_eq!(
        row.infection_acquisition_events_in_preexisting_non_carriers_by_bacteria(),
        preexisting_non_carrier
    );
    assert_eq!(
        row.infection_acquisition_events_with_any_r_in_preexisting_carriers_by_bacteria(),
        any_r_preexisting_carrier
    );
    assert_eq!(
        row.infection_acquisition_events_with_any_r_in_preexisting_non_carriers_by_bacteria(),
        any_r_preexisting_non_carrier
    );
    assert_eq!(
        row.infection_acquisition_events_carrier_at_acquisition_by_bacteria(),
        carrier_at_acquisition
    );
    assert_eq!(
        row.infection_acquisition_events_non_carrier_at_acquisition_by_bacteria(),
        non_carrier_at_acquisition
    );
    assert_eq!(
        row.infection_acquisition_events_under_5_by_bacteria(),
        under_5
    );
    assert_eq!(
        row.infection_acquisition_events_over_65_by_bacteria(),
        over_65
    );
    assert_eq!(
        row.infection_acquisition_events_by_bacteria_home_region(),
        home_plane
    );
    assert_eq!(
        row.hospital_acquisition_events_by_bacteria_region(),
        hospital_plane
    );
    assert_eq!(
        row.infection_acquisition_events_with_any_r_hospital_by_bacteria(),
        any_r_hospital
    );
    assert_eq!(
        row.infection_acquisition_events_with_any_r_community_by_bacteria(),
        any_r_community
    );
    for region in 0..V1_OUTPUT_REGION_COUNT {
        assert!(
            cases.iter().any(
                |&(person, _, _, _)| contexts[person].region as usize == region
                    && contexts[person].in_hospital
            ),
            "region {region} is exercised in hospital"
        );
        assert!(
            cases.iter().any(
                |&(person, _, _, _)| contexts[person].region as usize == region
                    && !contexts[person].in_hospital
            ),
            "region {region} is exercised in community"
        );
    }
}

#[test]
fn infection_acquisition_observes_post_carriage_progression_state() {
    const DAY: u64 = 25_550;
    let (mut shard, program) = route_test_shard(1);
    reset_route_test_state(
        &mut shard,
        1,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    shard.acquisition_events = true;
    shard.microbiome_clearance = true;
    let person = 0usize;
    let context = shard.acquisition_population.context(person);
    let bacteria = (0..program.bacteria_count())
        .find(|&bacteria| {
            shard
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, context.in_hospital)
                > 0.0
        })
        .expect("fixture requires a positive infection source");

    insert_route_test_microbiome(&mut shard, &program, person, bacteria, 0);
    shard
        .acquisition_population
        .set_microbiome(bacteria, person, true);
    shard.schedule_microbiome_clearance(person, bacteria, DAY as u32, DAY - 1);

    // The pinned stream's human-source draw is zero and therefore passes
    // every positive source probability without a runtime search.
    let stream = 0x24e0_a7a0_b865_909cu64;
    shard.forced_microbiome_events_for_test.clear();
    shard.forced_infection_events_for_test = vec![AcquisitionEvent::new_for_test(
        person as u32,
        bacteria as u8,
        context,
        stream,
    )];
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();

    let report = shard.apply_acquisition_events_with_clearance_prefetch(DAY, 0xA17E_5EED, 0);
    assert_eq!(report.infection.events, 1);
    assert_eq!(report.infection_prevented, 0);
    assert_eq!(report.microbiome_progress_clearances, 1);
    assert!(!shard.microbiomes.contains(person, bacteria));
    let infection = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the forced infection must be committed");
    assert_eq!(
        shard.infections[bacteria].clinical_flags[infection.record as usize] & INFECTION_CARRIER,
        0,
        "the committed infection must observe post-clearance carriage"
    );

    shard.daily_summary.finish_distinct_people();
    let log = publish_daily_summary(&mut shard, DAY);
    let row = log.row(0).expect("one acquisition row");
    assert_eq!(
        row.infection_acquisition_events_in_preexisting_carriers_by_bacteria()[bacteria],
        1,
        "S26 freezes the pre-rule carriage state"
    );
    assert_eq!(
        row.infection_acquisition_events_carrier_at_acquisition_by_bacteria()[bacteria],
        0,
        "S53 observes carriage after same-day progression"
    );
    assert_eq!(
        row.infection_acquisition_events_non_carrier_at_acquisition_by_bacteria()[bacteria],
        1,
        "S54 observes carriage after same-day progression"
    );
}

#[test]
fn acquisition_context_disabled_collection_preserves_rng_and_model_state() {
    let (mut enabled, enabled_program) = route_test_shard(1);
    let (mut disabled, disabled_program) = route_test_shard(1);
    for (shard, program) in [
        (&mut enabled, &enabled_program),
        (&mut disabled, &disabled_program),
    ] {
        reset_route_test_state(
            shard,
            1,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        shard.acquisition_events = true;
        shard.acquisition_population = AcquisitionPopulation::new(
            0,
            vec![AcquisitionPersonContext::from_person_values(
                4, 1, 1_825, false,
            )],
            vec![0.0],
            program.bacteria_count(),
            &shard.acquisition_envelopes,
        );
        shard.region_living_by_person[0] = 1;
        shard.age_days_at_anchor_by_person[0] = 1_824;
        shard.age_anchor_day = None;
    }
    let bacteria = (0..enabled_program.bacteria_count())
        .find(|&bacteria| {
            enabled
                .acquisition_program
                .infection_human_reservoir_probability(bacteria, false)
                > 0.0
        })
        .expect("fixture requires a positive community human reservoir");
    let context = enabled.acquisition_population.context(0);
    assert_eq!(context, disabled.acquisition_population.context(0));
    let human_probability = enabled
        .acquisition_program
        .infection_human_reservoir_probability(bacteria, false);
    let stream = (0u64..4_096)
        .find(|&stream| unit_f64(splitmix64(stream ^ 0x4528_21E6_38D0_1377)) < human_probability)
        .expect("a bounded human-reservoir stream must exist");
    let event = AcquisitionEvent::new_for_test(0, bacteria as u8, context, stream);
    enabled.forced_microbiome_events_for_test.clear();
    disabled.forced_microbiome_events_for_test.clear();
    enabled.forced_infection_events_for_test = vec![event];
    disabled.forced_infection_events_for_test = vec![event];
    enabled.daily_summary.begin_day(true);
    disabled.daily_summary.begin_day(false);
    enabled.treatments.rebuild_activity_snapshot();
    disabled.treatments.rebuild_activity_snapshot();

    let enabled_report = enabled.apply_acquisition_events(0, 0xA17E_5EED);
    let disabled_report = disabled.apply_acquisition_events(0, 0xA17E_5EED);
    assert_eq!(
        GenerationReportProjection::capture(&enabled_report.microbiome),
        GenerationReportProjection::capture(&disabled_report.microbiome)
    );
    assert_eq!(
        GenerationReportProjection::capture(&enabled_report.infection),
        GenerationReportProjection::capture(&disabled_report.infection)
    );
    let deterministic_report = |report: &AcquisitionApplyReport| {
        [
            report.microbiome_treated_events,
            report.treated_baseline_clearances,
            report.infection_prevented,
            report.same_day_microbiome_clearances,
            report.same_day_treated_microbiome_clearances,
            report.local_persistence_incorporations_infection,
            report.local_persistence_incorporations_carriage,
            report.local_persistence_sample_hits_infection,
            report.local_persistence_sample_hits_carriage,
            report.native_full_evaluations,
            report.scalar_postprocess_applies,
            report.checksum,
        ]
    };
    assert_eq!(
        deterministic_report(&enabled_report),
        deterministic_report(&disabled_report),
        "retained acquisition output changes neither RNG cadence nor deterministic report state"
    );
    let enabled_record = enabled
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("enabled route commits one infection")
        .record as usize;
    let disabled_record = disabled
        .person_infections
        .find_bacteria(0, bacteria)
        .expect("disabled route commits one infection")
        .record as usize;
    assert_eq!(
        infection_record_projection(&enabled, bacteria, enabled_record),
        infection_record_projection(&disabled, bacteria, disabled_record)
    );
    assert!((0..enabled_program.bacteria_count()).all(|candidate| {
        enabled.acquisition_population.is_infected(candidate, 0)
            == disabled.acquisition_population.is_infected(candidate, 0)
    }));
    assert_eq!(
        enabled.active_infections_by_person,
        disabled.active_infections_by_person
    );
    assert_eq!(
        enabled.current_state.reportable_infections(0),
        disabled.current_state.reportable_infections(0)
    );
    assert_eq!(
        enabled.current_state.resistant_infections(0),
        disabled.current_state.resistant_infections(0)
    );
    assert_eq!(
        enabled.current_state.primary_syndrome(0),
        disabled.current_state.primary_syndrome(0)
    );

    enabled.daily_summary.finish_distinct_people();
    let log = publish_daily_summary(&mut enabled, 0);
    let row = log.row(0).expect("one enabled retained row");
    assert_eq!(row.scalar(DailyScalar::InfectionAcquisitionEvents), 1);
    assert_eq!(
        row.infection_acquisition_events_by_bacteria_home_region()
            [bacteria * V1_OUTPUT_REGION_COUNT + 1],
        1
    );
}

#[test]
fn lingering_contract_positive_episode_blocks_production_generation() {
    // Current-upstream episode ownership through REAL production
    // generation and apply: the owned below-threshold pair is walked by
    // the envelope scan but never eligible and never draws, while the
    // identical state with the predicate removed emits the exact pinned
    // witness event (proving the walk itself is untouched). The narrow
    // cfg(test) envelope seam zeroes all non-target envelopes while
    // preserving scalar production generation. Pinned witness
    // (independently verified offline from the exact splitmix64
    // arithmetic): internal generation seed 0xa36e51460f323eff, day
    // 25,552, event stream 0x00042e9d92adc0c6 (visit unit
    // 0.9999999999999999, event unit 0.000063813657724232087, above
    // the fixture ratio so the unblocked control emits).
    let people = 1usize;
    let (mut shard, program) = route_test_shard_with_store_and_config(
        crate::config::reference_inputs_for_test(),
        route_test_config(people),
        true,
        true,
    );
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
    shard.acquisition_native_postprocess_avx512 = false;
    shard.acquisition_native_traversal_avx512 = false;
    shard.acquisition_decomposition = false;
    let bacteria = 0usize;
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let schedule_after_fresh = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    let context_idx = shard.acquisition_population.context(journey.person).index();
    shard.acquisition_envelopes = std::sync::Arc::new(
        shard
            .acquisition_envelopes
            .zeroed_except_infection(bacteria, context_idx),
    );
    let witness_apply_seed = 0xb077_db68_0c42_4dbbu64;
    let witness_day = 25_552u64;
    let witness_infection_seed = witness_apply_seed ^ 0x1319_8A2E_0370_7344;
    let envelope = shard
        .acquisition_envelopes
        .infection(bacteria, context_idx)
        .0;
    assert_eq!(
        envelope, 1.1259782780774507e-7,
        "the exact v1-fast-math fixture infection envelope (logistic(-16.0))"
    );
    let pair_probability = shard.acquisition_program.infection_probability(
        bacteria,
        shard.acquisition_population.context(journey.person),
        shard
            .acquisition_population
            .is_vaccinated(bacteria, journey.person),
        shard.microbiomes.contains(journey.person, bacteria),
        shard.acquisition_population.disruption(journey.person),
        witness_day,
    );
    assert_eq!(
        pair_probability, 5.592442373376619e-8,
        "the exact v1-fast-math fixture pair probability (logistic(-16.7))"
    );
    // The pinned generation itself: exactly one group, one candidate,
    // zero eligibility, zero events under the production predicate.
    let production_predicate = shard.infection_episode_present_predicate();
    assert!(production_predicate(bacteria as u8, journey.person as u32));
    let mut generated = Vec::new();
    let generation_report = shard.acquisition_population.generate_infection_events(
        &shard.acquisition_program,
        &shard.acquisition_envelopes,
        witness_day,
        witness_infection_seed,
        &mut generated,
        &production_predicate,
        None,
    );
    drop(production_predicate);
    assert_eq!(generation_report.groups_visited, 1, "one group visited");
    assert_eq!(
        generation_report.envelope_candidates, 1,
        "one envelope candidate"
    );
    assert_eq!(
        generation_report.eligible_candidates, 0,
        "the owned pair has zero eligibility"
    );
    assert_eq!(generation_report.events, 0, "no generated event");
    assert!(generated.is_empty());
    // Control: with the predicate removed, the identical walk emits the
    // exact pinned event, proving the block is the only difference.
    let block_none = |_: u8, _: u32| false;
    let mut unblocked_events = Vec::new();
    let unblocked_report = shard.acquisition_population.generate_infection_events(
        &shard.acquisition_program,
        &shard.acquisition_envelopes,
        witness_day,
        witness_infection_seed,
        &mut unblocked_events,
        &block_none,
        None,
    );
    assert_eq!(
        generation_report.envelope_candidates, unblocked_report.envelope_candidates,
        "the envelope walk is predicate-independent"
    );
    assert_eq!(unblocked_report.eligible_candidates, 1);
    assert_eq!(
        unblocked_events.len(),
        1,
        "block-none emits exactly one event"
    );
    assert_eq!(
        unblocked_events[0].stream, 0x0004_2e9d_92ad_c0c6u64,
        "…and it is the exact pinned target event"
    );
    assert_eq!(unblocked_events[0].person as usize, journey.person);
    assert_eq!(unblocked_events[0].bacteria as usize, bacteria);
    // Top-level transaction over the same state: zero events, zero
    // prevention, the owned record retained exactly.
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(witness_day, witness_apply_seed);
    assert_eq!(
        report.infection.events, 0,
        "the owned pair never generates an event to evaluate"
    );
    assert_eq!(report.infection_prevented, 0, "no gate is ever reached");
    assert_eq!(
        report.microbiome.events, 0,
        "the seam zeroed every microbiome envelope"
    );
    let infection = &shard.infections[bacteria];
    assert_eq!(
        infection.len(),
        1,
        "exactly one record: the owned episode is retained"
    );
    let retained = shard
        .person_infections
        .find_bacteria(journey.person, bacteria)
        .expect("one canonical owner after the blocked generation")
        .record as usize;
    assert_eq!(retained, journey.record);
    assert_eq!(
        infection.stream[retained],
        record_stream_of(journey.fresh_stream),
        "the retained record keeps its original dating"
    );
    assert_eq!(
        infection.level[retained], journey.band_level,
        "the retained record keeps its band level"
    );
    assert_eq!(
        infection.antibiotic_effect[retained], STALE_EFFECT_SENTINEL,
        "the stored numerator survives the blocked day untouched"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(journey.person, bacteria),
        schedule_after_fresh,
        "a blocked day never re-dates the follow-up schedule"
    );
    // Committed incidence: nothing moves on any plane.
    shard.daily_summary.finish_distinct_people();
    let incidence_log = publish_daily_summary(&mut shard, 1);
    let incidence_row = incidence_log
        .row(incidence_log.len() - 1)
        .expect("one committed zero-incidence row");
    assert_eq!(incidence_row.scalar(DailyScalar::NewlyInfectedCount), 0);
    assert_eq!(
        incidence_row.scalar(DailyScalar::InfectionAcquisitionEvents),
        0
    );
    assert_eq!(incidence_row.scalar(DailyScalar::InfectionsPrevented), 0);
    assert!(
        incidence_row
            .by_bacteria(DailyBacteriaCount::NewlyInfected)
            .iter()
            .all(|&count| count == 0),
        "no bacterium receives incidence from a blocked pair"
    );
    assert!(
        incidence_row
            .infection_acquisition_people_by_syndrome()
            .iter()
            .all(|&count| count == 0),
        "a blocked pair never enters S82"
    );
    // Schedule drain through the production wheel: the retained
    // record's original evaluation still fires exactly once, on its own
    // original day.
    let evaluation_days = shard.treatment_program.drug_evaluation_days() as u64;
    let (evaluated, used) = shard
        .post_infection_evaluations
        .evaluate_due(25_550 + evaluation_days, |_, _| Some(true));
    assert_eq!(
        (evaluated, used),
        (1, 1),
        "the retained record's evaluation survives the blocked day"
    );
    let (re_evaluated, _) = shard
        .post_infection_evaluations
        .evaluate_due(25_550 + evaluation_days, |_, _| Some(true));
    assert_eq!(re_evaluated, 0, "an already-evaluated record never refires");
    {
        let log = commit_route_test_day(&mut shard, 2);
        let row = log.row(log.len() - 1).expect("one committed row");
        assert_published_context_matches_oracle(&shard, row);
    }
}

#[test]
fn lingering_contract_duplicate_same_pair_batch_rejects_idempotently() {
    // Two forced events for the same owned pair can coexist in one
    // batch. Under current-upstream episode ownership both are rejected
    // by the writer's classification recheck: every committed incidence
    // plane stays at zero, the retained record is byte-for-byte stable,
    // and the follow-up wheel is never re-dated.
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
    let old_schedule = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    let day = 25_552u64;
    let event_stream = 0xbd1e_67e1_d119_5acau64;
    let event = AcquisitionEvent::new_for_test(
        journey.person as u32,
        bacteria as u8,
        journey.context,
        event_stream,
    );
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![event, event];
    shard.daily_summary.begin_day(true);
    shard.treatments.rebuild_activity_snapshot();
    let report = shard.apply_acquisition_events(day, 0xBEE5_0010);
    assert_eq!(
        report.infection.events, 2,
        "both forced events are evaluated"
    );
    assert_eq!(report.microbiome.events, 0);
    assert_eq!(report.infection_prevented, 0);

    let infection = &shard.infections[bacteria];
    assert_eq!(infection.len(), 1, "the owned record is retained");
    let record = shard
        .person_infections
        .find_bacteria(journey.person, bacteria)
        .expect("one canonical owner")
        .record as usize;
    assert_eq!(
        record, journey.record,
        "the retained record is the same record"
    );
    assert_eq!(
        infection.stream[record],
        record_stream_of(journey.fresh_stream),
        "neither duplicate re-dates the record"
    );
    assert_eq!(infection.level[record], journey.band_level);
    assert_eq!(
        infection.antibiotic_effect[record], STALE_EFFECT_SENTINEL,
        "neither duplicate touches the stored numerator"
    );
    assert_eq!(shard.active_infections_by_person[journey.person], 1);
    assert_eq!(
        shard.active_above_eps_infections_by_person[journey.person],
        0
    );
    let schedule = shard
        .post_infection_evaluations
        .scheduled_start_day_and_generation(journey.person, bacteria);
    assert_eq!(
        schedule, old_schedule,
        "neither duplicate re-dates the wheel"
    );

    shard.daily_summary.finish_distinct_people();
    let incidence_log = publish_daily_summary(&mut shard, 1);
    let row = incidence_log
        .row(incidence_log.len() - 1)
        .expect("one committed incidence row");
    assert_eq!(row.scalar(DailyScalar::InfectionAcquisitionEvents), 0);
    assert_eq!(row.scalar(DailyScalar::NewlyInfectedCount), 0);
    assert_eq!(
        row.by_bacteria(DailyBacteriaCount::NewlyInfected)[bacteria],
        0
    );
    assert!(
        row.by_bacteria(DailyBacteriaCount::NewlyInfected)
            .iter()
            .all(|&count| count == 0),
        "no duplicate commits any acquisition incidence"
    );

    let evaluation_days = shard.treatment_program.drug_evaluation_days() as u64;
    let (evaluated, used) = shard
        .post_infection_evaluations
        .evaluate_due(25_549 + evaluation_days, |_, _| Some(true));
    assert_eq!(
        (evaluated, used),
        (0, 0),
        "the retained record's own schedule still governs its wheel"
    );
    let (original_evaluated, original_used) = shard
        .post_infection_evaluations
        .evaluate_due(25_550 + evaluation_days, |_, _| Some(true));
    assert_eq!(
        (original_evaluated, original_used),
        (1, 1),
        "the original evaluation fires exactly once on its own day"
    );
}

#[test]
fn lingering_contract_retained_record_recomputes_activity_without_emission() {
    // On the next application, recompute the lingering generation's
    // numerator from its current genotype and exposures. The sentinel
    // must be overwritten and the result must reach progression. A
    // stage starting at or below INFECTION_EPS emits no S10-S13
    // observation. For a fresh acquisition on an unowned pair of the
    // same bacterium, day zero uses the deferred route. The numerator
    // stays zero while denominator sums still emit. Computation and
    // application begin on its first eligible day.
    let people = 64usize;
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
    let drug = (0..program.drug_count())
        .max_by(|&a, &b| {
            program.pair_potency()[program.pair_index(bacteria, a)]
                .total_cmp(&program.pair_potency()[program.pair_index(bacteria, b)])
        })
        .expect("at least one drug");
    assert!(
        program.pair_potency()[program.pair_index(bacteria, drug)] > 0.5,
        "the journey needs a potent drug"
    );
    // Arm a small exposure: large enough to exercise the recompute,
    // small enough that the applied effect cannot drive the band level
    // below the physical-retirement threshold mid-journey.
    let exposure_level = 0.05f64;
    let _ = shard
        .treatments
        .start(journey.person, drug, 25_551, exposure_level);
    shard.treatments.rebuild_activity_snapshot();
    assert_eq!(
        shard.infections[bacteria].antibiotic_effect[journey.record], STALE_EFFECT_SENTINEL,
        "the stale sentinel is in place before the next stage"
    );
    shard.apply_activity(25_551, 0xAC71_0001);
    let recomputed = shard.infections[bacteria].antibiotic_effect[journey.record];
    assert_ne!(
        recomputed, STALE_EFFECT_SENTINEL,
        "the stored numerator is overwritten, never reused"
    );
    let profile = shard
        .infection_genotypes
        .profile(bacteria, shard.infections[bacteria].profile[journey.record]);
    let [expected, _, _, _] = activity_terms(
        &program,
        bacteria,
        drug,
        shard.infections[bacteria].syndrome[journey.record] as usize,
        exposure_level,
        profile[drug],
    );
    assert_eq!(
        recomputed, expected,
        "the numerator is recomputed from the retained generation's current genotype and exposures"
    );
    assert_eq!(
        shard.activity_sum_by_bacteria[bacteria], 0.0,
        "no applied-activity observation at/below INFECTION_EPS"
    );
    assert_eq!(shard.max_activity_sum_by_bacteria[bacteria], 0.0);
    assert_eq!(shard.pure_activity_sum_by_bacteria[bacteria], 0.0);
    assert_eq!(shard.max_pure_activity_sum_by_bacteria[bacteria], 0.0);
    // The recomputed numerator feeds the next progression step with the
    // exact step arithmetic (continued scientific application).
    let level_before = shard.infections[bacteria].level[journey.record];
    shard.infections[bacteria].baseline_change[journey.record] = 0.0;
    shard.infections[bacteria].response_multiplier[journey.record] = 1.0;
    shard.progress_infections(25_552, 0xD1A6_0005);
    assert_eq!(
        shard.infections[bacteria].level[journey.record],
        infection_level_step(
            level_before,
            0.0,
            recomputed,
            1.0,
            program.bacteria_max_level()[bacteria],
        ),
        "failed/no-event lingering continues scientific application through progression"
    );
    // Use a different unowned pair of the same bacterium to check fresh
    // numerator timing. Episode ownership prevents replacing the
    // already-owned pair. The bound exposure(0.05) × maximum
    // potency(0.9) = 0.045 holds for every sampled genotype. The
    // prevention gate therefore cannot fire. Assert the bound and use
    // the pinned fresh stream without searching.
    let day = 25_553u64;
    let potency = program.pair_potency()[program.pair_index(bacteria, drug)];
    assert!(
        potency * exposure_level <= 0.5,
        "the analytic no-prevention bound requires potency * exposure <= 0.5, got {}",
        potency * exposure_level
    );
    let fresh_person = (0..shard.people)
        .filter(|&person| {
            person != journey.person
                && !shard.microbiomes.contains(person, bacteria)
                && !shard.acquisition_population.is_infected(bacteria, person)
                && shard
                    .treatments
                    .activity_exposures_for_person(person)
                    .is_empty()
                && shard
                    .acquisition_program
                    .infection_human_reservoir_probability(
                        bacteria,
                        shard.acquisition_population.context(person).in_hospital,
                    )
                    > 0.0
        })
        .next()
        .expect("an untreated unowned fresh pair must exist");
    let fresh_context = shard.acquisition_population.context(fresh_person);
    let _ = shard
        .treatments
        .start(fresh_person, drug, 25_551, exposure_level);
    shard.treatments.rebuild_activity_snapshot();
    let accepted_event = AcquisitionEvent::new_for_test(
        fresh_person as u32,
        journey.bacteria as u8,
        fresh_context,
        0xbd1e_67e1_d119_5acau64,
    );
    shard.forced_microbiome_events_for_test = Vec::new();
    shard.forced_infection_events_for_test = vec![accepted_event];
    shard.daily_summary.begin_day(false);
    let report = shard.apply_acquisition_events(day, 0xBEE5_0001);
    assert_eq!(report.infection.events, 1);
    assert_eq!(report.infection_prevented, 0);
    let new_record = shard
        .person_infections
        .find_bacteria(fresh_person, bacteria)
        .expect("one canonical owner after the fresh acquisition")
        .record as usize;
    let infection = &shard.infections[bacteria];
    assert_eq!(infection.antibiotic_effect[new_record], 0.0);
    assert_eq!(
        infection.resistance_activity_eligible_day[new_record] as u64,
        day + 1,
        "the fresh-route timing: zero numerator on day zero"
    );
    // Day zero: the deferred route emits denominator sums but neither
    // the numerator nor the applied sum.
    shard.apply_activity(day, 0xAC71_0002);
    assert_eq!(
        shard.infections[bacteria].antibiotic_effect[new_record], 0.0,
        "day zero keeps a zero numerator"
    );
    assert!(
        shard.max_pure_activity_sum_by_bacteria[bacteria] > 0.0,
        "day zero still emits the max-potency denominator sum"
    );
    assert_eq!(
        shard.activity_sum_by_bacteria[bacteria], 0.0,
        "day zero emits no applied sum (zero numerator)"
    );
    // The eligible day: the numerator is computed from the new
    // generation's genotype and, being above EPS, S10-S13 sums emit.
    shard.apply_activity(day + 1, 0xAC71_0003);
    let new_recomputed = shard.infections[bacteria].antibiotic_effect[new_record];
    let new_profile = shard
        .infection_genotypes
        .profile(bacteria, shard.infections[bacteria].profile[new_record]);
    let [new_expected, _, _, _] = activity_terms(
        &program,
        bacteria,
        drug,
        shard.infections[bacteria].syndrome[new_record] as usize,
        exposure_level,
        new_profile[drug],
    );
    assert_eq!(
        new_recomputed, new_expected,
        "the fresh record's first computed numerator comes from its own genotype"
    );
    assert!(
        shard.max_pure_activity_sum_by_bacteria[bacteria] > 0.0,
        "above EPS on the eligible day, S10-S13 sums emit"
    );
}

#[test]
fn lingering_contract_failure_memory_outlives_episode_records() {
    // The official `date_last_drug_failure[b_idx]` survives rejected
    // reacquisition and physical retirement. Selection uses it only
    // within the exact memory window and while the same bacterium has
    // an above-EPS record (official rules:4103-4118, :4181-4197).
    // Create history through the production treatment-failure write.
    // Use direct assignment only to isolate exact boundaries.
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
    let journey = lingering_fixture(&mut shard, &program, bacteria, 25_550);
    let person = journey.person;
    // The fading record cannot itself fail therapy. The same person's earlier
    // failure remains in memory, and influences selection again after rebound.
    assert!(
        shard.treatment_program.treatment_failure_enabled(),
        "the guard needs treatment failure enabled"
    );
    let start_level = shard.infections[bacteria].level[journey.record];
    assert!(
        shard
            .treatment_program
            .treatment_failed(start_level, start_level),
        "the arranged start/current comparison must assess as failed"
    );
    shard.infections[bacteria].mark_treatment_course(journey.record, start_level, 1.0);
    let assessment_day = shard.treatment_program.treatment_failure_assessment_day(
        bacteria,
        shard.infections[bacteria].syndrome[journey.record],
    );
    shard.infections[bacteria].days_on_treatment[journey.record] = assessment_day;
    let day = 25_551u64;
    shard.progress_treatment_tracking(day, 0x7A11_0001);
    assert_eq!(
        shard
            .treatment_failure_history
            .failure_day(person, bacteria),
        i32::MIN
    );
    shard
        .treatment_failure_history
        .record_failure(person, bacteria, day as i32);
    // Lingering: the history exists but has no selection influence.
    let context = shard.treatment_selection_context(person, day);
    assert_eq!(
        context.recent_failure_bacteria_mask & (1u64 << bacteria),
        0,
        "a lingering pair's history has no selection influence"
    );
    // Ordinary rebound: the same history becomes effective again.
    park_at_exact_level(&mut shard, &journey, INFECTION_EPS, day + 1);
    step_to_exact_level(&mut shard, &journey, eps_successor, day + 2);
    let context = shard.treatment_selection_context(person, day);
    assert_ne!(
        context.recent_failure_bacteria_mask & (1u64 << bacteria),
        0,
        "the same-bacterium rebound re-enables the history's influence"
    );
    // Exact window boundary: elapsed == memory_days is inside, one day
    // later is outside.
    let memory_days = i64::from(shard.treatment_program.drug_failure_memory_days());
    let inside_day = day + memory_days as u64;
    let context = shard.treatment_selection_context(person, inside_day);
    assert_ne!(
        context.recent_failure_bacteria_mask & (1u64 << bacteria),
        0,
        "elapsed == memory_days stays inside the window"
    );
    let context = shard.treatment_selection_context(person, inside_day + 1);
    assert_eq!(
        context.recent_failure_bacteria_mask & (1u64 << bacteria),
        0,
        "elapsed == memory_days + 1 expires the influence exactly"
    );
    // Rejected reacquisition on the owned (now rebound-active) pair:
    // the retained episode and its history are untouched, and the
    // active retained record carries the influence.
    let (_report, _stream) = apply_second_event(&mut shard, &journey, day + 3);
    assert_eq!(
        shard
            .treatment_failure_history
            .failure_day(person, bacteria),
        day as i32,
        "a rejected reacquisition must not discard the failure memory"
    );
    let context = shard.treatment_selection_context(person, day);
    assert_ne!(
        context.recent_failure_bacteria_mask & (1u64 << bacteria),
        0,
        "the active retained record carries the history's influence"
    );
    // Physical retirement through production: the memory persists, its
    // influence goes absent.
    shard.steady_state_clearance_replacement = false;
    let new_record = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the retained record exists")
        .record as usize;
    let infection = &mut shard.infections[bacteria];
    infection.baseline_change[new_record] = -1.0;
    shard.progress_infections(day + 4, 0xD1A6_0006);
    assert!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .is_none(),
        "the record retired through production"
    );
    assert_eq!(
        shard
            .treatment_failure_history
            .failure_day(person, bacteria),
        day as i32,
        "physical retirement must not discard the failure memory"
    );
    let context = shard.treatment_selection_context(person, day);
    assert_eq!(
        context.recent_failure_bacteria_mask, 0,
        "an absent pair's history has no influence, and an unrelated\n\
         active record does not unlock it"
    );
    // A failure on a currently active, never-identified bacterium must
    // appear in the active-gated mask (official targeted reserve
    // accepts recent failure from any active bacterium).
    let other = 1usize;
    let other_record = push_route_test_infection(&mut shard, &program, person, other, 0, 0);
    assert_eq!(
        shard.infections[other].diagnostic_slot[other_record], NO_DIAGNOSTIC_SLOT,
        "the other bacterium is active but never identified"
    );
    shard
        .treatment_failure_history
        .record_failure(person, other, day as i32);
    let context = shard.treatment_selection_context(person, day);
    assert_ne!(
        context.recent_failure_bacteria_mask & (1u64 << other),
        0,
        "failure on a currently active, non-identified bacterium is influential"
    );
    assert_eq!(
        context.identified_bacteria_mask & (1u64 << other),
        0,
        "…while never having been identified"
    );
}
