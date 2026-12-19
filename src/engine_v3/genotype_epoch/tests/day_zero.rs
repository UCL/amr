use super::*;

/// Complete declared route-neutral state after that day's pre-frontier
/// work and before any progression. Contains no committed daily row,
/// row placeholder, log handle, or value derived from a later commit.
#[derive(Debug, Clone, PartialEq)]
struct PreProgressionProjection {
    state: MicrobiomeRouteProjection,
    apply_report: Option<ApplyReportProjection>,
}

/// Compare every declared non-carrier field of two named record
/// projections individually. The carrier bit is the only permitted
/// difference (the deferred reconciliation may clear it exactly once);
/// the whole clinical-flag word is never compared for equality.
fn assert_non_carrier_record_fields_eq(
    left: &NamedInfectionRecordProjection,
    right: &NamedInfectionRecordProjection,
) {
    assert_eq!(left.person, right.person);
    assert_eq!(left.stream, right.stream);
    assert_eq!(left.any_mask, right.any_mask);
    assert_eq!(left.majority_mask, right.majority_mask);
    assert_eq!(left.profile, right.profile);
    assert_eq!(left.syndrome, right.syndrome);
    assert_eq!(left.level_bits, right.level_bits);
    assert_eq!(left.baseline_change_bits, right.baseline_change_bits);
    assert_eq!(
        left.response_multiplier_bits,
        right.response_multiplier_bits
    );
    assert_eq!(
        left.level_at_treatment_start_bits,
        right.level_at_treatment_start_bits
    );
    assert_eq!(left.days_on_treatment, right.days_on_treatment);
    assert_eq!(
        left.treatment_failure_assessed,
        right.treatment_failure_assessed
    );
    assert_eq!(
        left.treatment_tracking_position,
        right.treatment_tracking_position
    );
    assert_eq!(
        left.drug_stopped_with_infection_day,
        right.drug_stopped_with_infection_day
    );
    assert_eq!(
        left.level_at_drug_cessation_bits,
        right.level_at_drug_cessation_bits
    );
    assert_eq!(left.stopped_drug, right.stopped_drug);
    assert_eq!(left.restart_window_assessed, right.restart_window_assessed);
    assert_eq!(
        left.restart_tracking_position,
        right.restart_tracking_position
    );
    assert_eq!(left.antibiotic_effect_bits, right.antibiotic_effect_bits);
    assert_eq!(
        left.resistance_activity_eligible_day,
        right.resistance_activity_eligible_day
    );
    assert_eq!(
        left.clearance_base_log_odds_bits,
        right.clearance_base_log_odds_bits
    );
    assert_eq!(left.clearance_duration_days, right.clearance_duration_days);
    assert_eq!(left.non_carrier_flags, right.non_carrier_flags);
    assert_eq!(left.sepsis_duration_days, right.sepsis_duration_days);
    assert_eq!(left.diagnostic_slot, right.diagnostic_slot);
    assert_eq!(left.person_link, right.person_link);
}

/// Complete named typed owned projection of one apply report: both
/// complete nested generation reports, every declared scalar and
/// checksum, and all six declared `Duration` fields.
#[derive(Debug, Clone, PartialEq)]
struct ApplyReportProjection {
    microbiome: GenerationReportProjection,
    infection: GenerationReportProjection,
    microbiome_treated_events: u64,
    treated_baseline_clearances: u64,
    infection_prevented: u64,
    same_day_microbiome_clearances: u64,
    same_day_treated_microbiome_clearances: u64,
    local_persistence_incorporations_infection: u64,
    local_persistence_incorporations_carriage: u64,
    local_persistence_sample_hits_infection: u64,
    local_persistence_sample_hits_carriage: u64,
    native_full_evaluations: u64,
    infection_generation_elapsed: Duration,
    microbiome_generation_elapsed: Duration,
    microbiome_evaluation_elapsed: Duration,
    genotype_activation_elapsed: Duration,
    pair_commit_elapsed: Duration,
    infection_application_elapsed: Duration,
    checksum: u64,
}

fn apply_report_projection(report: &AcquisitionApplyReport) -> ApplyReportProjection {
    ApplyReportProjection {
        microbiome: GenerationReportProjection::capture(&report.microbiome),
        infection: GenerationReportProjection::capture(&report.infection),
        microbiome_treated_events: report.microbiome_treated_events,
        treated_baseline_clearances: report.treated_baseline_clearances,
        infection_prevented: report.infection_prevented,
        same_day_microbiome_clearances: report.same_day_microbiome_clearances,
        same_day_treated_microbiome_clearances: report.same_day_treated_microbiome_clearances,
        local_persistence_incorporations_infection: report
            .local_persistence_incorporations_infection,
        local_persistence_incorporations_carriage: report.local_persistence_incorporations_carriage,
        local_persistence_sample_hits_infection: report.local_persistence_sample_hits_infection,
        local_persistence_sample_hits_carriage: report.local_persistence_sample_hits_carriage,
        native_full_evaluations: report.native_full_evaluations,
        infection_generation_elapsed: report.infection_generation_elapsed,
        microbiome_generation_elapsed: report.microbiome_generation_elapsed,
        microbiome_evaluation_elapsed: report.microbiome_evaluation_elapsed,
        genotype_activation_elapsed: report.genotype_activation_elapsed,
        pair_commit_elapsed: report.pair_commit_elapsed,
        infection_application_elapsed: report.infection_application_elapsed,
        checksum: report.checksum,
    }
}

/// Reset that day's test acquisition scratch (step 1 of the production
/// day order), before any acquisition-day event is staged, so one day's
/// scratch can never accumulate into the next. The native traversal
/// scratch gets exactly one fresh exact-typed default assignment before
/// the measured phase — the anchored type is exactly six logical `Vec`
/// fields (`groups`, `candidates`, `resolved_masks`,
/// `canonical_group_offsets`, `canonical_group_cursors`,
/// `canonical_members`) with derived `Default`, so this one whole-value
/// assignment proves the logical empty start — and every on-drug word
/// is reset to zero. No second reset, replacement, clear, or default
/// assignment happens between the forced apply and the
/// post-apply/pre-publication checkpoint anywhere in these fixtures: a
/// post-apply reset that would erase residue is forbidden evidence.
/// Every mutation call site is statically unreachable during the
/// measured phase: all four `&mut microbiome_acquisition_native_scratch`
/// sites and both `microbiome_acquisition_on_drug_words` write sites
/// sit inside the `if run_generation` native traversal branch of
/// `apply_acquisition_events`; forced C disables generation
/// (`run_generation == false`), later C days never call apply, and D
/// never calls acquisition generation or apply at all.
fn reset_acquisition_scratch(shard: &mut GenotypeShard) {
    shard.forced_microbiome_events_for_test.clear();
    shard.forced_infection_events_for_test.clear();
    shard.microbiome_acquisition_events.clear();
    shard.infection_acquisition_events.clear();
    shard.microbiome_acquisition_masks.clear();
    shard.microbiome_new_pairs.clear();
    shard.pending_microbiome_acquisitions.clear();
    shard.microbiome_acquisition_native_scratch = AcquisitionNativeTraversalScratch::default();
    shard.microbiome_acquisition_on_drug_words.fill(0);
    shard.microbiome_acquisition_summary_preaggregated = false;
}

/// Requirement 1: compare all six native traversal scratch vectors to an
/// explicit literal fresh-empty value — exact empty contents, zero
/// length, and zero capacity for each — never `Default == Default` and
/// never an aggregate.
fn assert_native_scratch_fresh_default(shard: &GenotypeShard) {
    assert_eq!(
        shard
            .microbiome_acquisition_native_scratch
            .projected_for_test(),
        AcquisitionNativeTraversalScratchProjection {
            groups: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
            candidates: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
            resolved_masks: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
            canonical_group_offsets: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
            canonical_group_cursors: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
            canonical_members: NativeTraversalVectorProjection {
                values: Vec::new(),
                len: 0,
                capacity: 0,
            },
        },
        "all six native traversal vectors remain at the literal fresh-empty value"
    );
}

/// Assert every acquisition-generation/application scratch, staged
/// forced-event input, and pending acquisition work is empty (required
/// on every no-acquisition day before continuing), including every
/// on-drug word exactly zero.
fn assert_acquisition_scratch_empty(shard: &GenotypeShard) {
    assert!(shard.forced_microbiome_events_for_test.is_empty());
    assert!(shard.forced_infection_events_for_test.is_empty());
    assert!(shard.microbiome_acquisition_events.is_empty());
    assert!(shard.infection_acquisition_events.is_empty());
    assert!(shard.microbiome_acquisition_masks.is_empty());
    assert!(shard.microbiome_new_pairs.is_empty());
    assert!(shard.pending_microbiome_acquisitions.is_empty());
    // Non-vacuous on-drug emptiness: the real vector must be exactly
    // zero at its real length, and the fixed C/D fixtures have exactly
    // one word (people 64 or 1, both `div_ceil(64) == 1`).
    let expected_on_drug_words = vec![0; shard.people.div_ceil(64)];
    assert_eq!(
        expected_on_drug_words.len(),
        1,
        "the fixed C/D fixture has exactly one on-drug word"
    );
    assert_eq!(
        shard.microbiome_acquisition_on_drug_words, expected_on_drug_words,
        "the on-drug word vector is exactly zero before the measured phase"
    );
    assert!(!shard.microbiome_acquisition_summary_preaggregated);
    assert_native_scratch_fresh_default(shard);
}

// ------------------------------------------------------------------
// Day-zero clearance and survival with fixed initial conditions (fixture C)
// ------------------------------------------------------------------

/// One day-zero leg's complete evidence: the row-free pre-progression
/// projections for every observed day (day zero including every
/// apply-report field), the route-neutral progression outputs, and the
/// paired committed daily/context projections for every observed day.
#[derive(Debug, PartialEq)]
struct DayZeroLegOutcome {
    pre: Vec<PreProgressionProjection>,
    progress: Vec<(u64, u64, u64, u64, u64, u64)>,
    committed: Vec<CommittedDailyProjection>,
}

/// Run one fixed day-zero leg (same-day-clear or survivor; direct or
/// deferred acquisition commit) through the real acquisition apply and
/// production `progress_microbiomes` lifecycle. No entity, stream, or
/// seed is searched: every value is pinned by the caller and every
/// fixture condition is fail-closed.
fn run_day_zero_leg(survivor: bool, direct_commit: bool) -> DayZeroLegOutcome {
    const INIT_SEED: u64 = 0xC0DD_E5EED;
    const FORCED_STREAM: u64 = 0xA0F2_EE88_DA4D_0E57;
    // EQ-01 P2: XOR-compensated for entity 39 (identical mixer inputs as
    // the pre-adoption entity-0 seeds; pure-algebra re-derivation).
    const CLEAR_APPLY_SEED: u64 = 0xAF38_3889_9343_60B5;
    const SURVIVOR_APPLY_SEED: u64 = 0xFF92_3439_68D7_D2F5;
    const DUE_DAY: u64 = 6;
    let apply_seed = if survivor {
        SURVIVOR_APPLY_SEED
    } else {
        CLEAR_APPLY_SEED
    };
    // EQ-01 P2: the adopted 775ab76 `demo_*` weights move the seed-fixed
    // sampler's band boundaries, so entity 0 now initializes unborn. Entity
    // 39 is the unique live, unhospitalized, age-bucket-2 person in the
    // pinned 64-person construction, re-derived by the same bit-exact
    // recomputation of the production sampler's arithmetic (VM-confirmed).
    let entity = 39usize;
    let kind = 0usize;
    let mut config = route_test_config(64);
    config.initialization = GenotypeEpochInitialization::CurrentDemography { seed: INIT_SEED };
    let (mut shard, _program) = route_test_shard_with_program_and_config(
        Arc::new(V3ScientificProgram::from_default_store()),
        config,
        true,
        true,
    );
    shard.acquisition_events = true;
    shard.acquisition_direct_microbiome_commit_override_for_test = Some(direct_commit);
    // Rebuild the dirty constructor snapshot before any snapshot-backed
    // read, then prove every fixture identity and condition (fail
    // closed, no search).
    shard.treatments.rebuild_activity_snapshot();
    assert_eq!(shard.people, 64, "pinned population");
    assert_eq!(shard.global_start, 0, "pinned global start");
    assert_eq!(shard.worker_id, 0, "pinned worker/shard index");
    assert!(
        shard.age_days_at_anchor_by_person[entity] >= 0,
        "the fixed target entity must be live"
    );
    assert!(
        !shard.microbiomes.contains(entity, kind),
        "no pre-existing target microbiome pair"
    );
    assert!(
        shard
            .person_infections
            .find_bacteria(entity, kind)
            .is_none(),
        "no pre-existing target infection owner"
    );
    assert!(
        shard.infections[kind]
            .person
            .iter()
            .all(|&owner| owner as usize != entity),
        "no pre-existing target infection slab record"
    );
    assert!(
        shard
            .treatments
            .activity_exposures_for_person(entity)
            .is_empty(),
        "no current target exposure"
    );
    // The fixed context derives from the deterministic source
    // construction (the same demography program constructor and sampler
    // the shard constructor used), never merely read back from the same
    // shard as its own evidence. The literal values below were proven
    // from that fixed source construction by an independent,
    // bit-exact-verified recomputation of the production sampler's
    // arithmetic; the in-test sampler is then required to agree exactly.
    let sampled = DemographyProgram::from_current_parameters().sample(39, INIT_SEED);
    assert_eq!(
        sampled.region_living, 4,
        "the fixed context's literal region is pinned from the source construction"
    );
    assert_eq!(
        sampled.age_days_at_anchor, 4_055,
        "the fixed context's literal age is pinned from the source construction"
    );
    assert!(
        !sampled.hospitalized,
        "the fixed context's literal hospitalization is pinned from the source construction"
    );
    let expected_context = AcquisitionPersonContext::from_person_values(
        sampled.region_living,
        sampled.region_living,
        sampled.age_days_at_anchor,
        sampled.hospitalized && sampled.age_days_at_anchor >= 0,
    );
    assert_eq!(expected_context.region, 4, "pinned literal context region");
    assert_eq!(
        expected_context.age_bucket, 2,
        "pinned literal context age bucket"
    );
    assert!(
        !expected_context.in_hospital,
        "pinned literal context hospital flag"
    );
    let context = shard.acquisition_population.context(entity);
    assert_eq!(
        context.region, expected_context.region,
        "the fixed context region derives from the deterministic source"
    );
    assert_eq!(
        context.age_bucket, expected_context.age_bucket,
        "the fixed context age bucket derives from the deterministic source"
    );
    assert_eq!(
        context.in_hospital, expected_context.in_hospital,
        "the fixed context hospital flag derives from the deterministic source"
    );
    let inheritance = shard
        .acquisition_program
        .microbiome_profile_inheritance_probability(kind, context.in_hospital, 1.0);
    assert!(
        inheritance > 0.0,
        "a positive applicable inheritance route must exist for the fixed target"
    );
    assert!(shard.forced_microbiome_events_for_test.is_empty());
    assert!(shard.forced_infection_events_for_test.is_empty());
    // Epoch zero has no shared decomposition bounds, so no native
    // traversal/full-evaluation route can engage there.
    assert!(
        shard
            .acquisition_envelopes
            .shared_decomposition_bounds(&shard.acquisition_program, 0)
            .is_none(),
        "epoch zero must take the generic fallback: no decomposition bounds"
    );
    // The fused commit installs a resistance schedule only for a
    // non-dynamic (untreated, community) acquisition; the complete
    // wheel-entry multiset is read from the real wheel projections
    // rather than derived.
    let initial_route = capture_microbiome_route_projection(&shard, entity, kind, 0);

    let mut pre = Vec::new();
    let mut progress = Vec::new();
    let mut committed = Vec::new();
    for day in 0..=7u64 {
        // Step 1: reset that day's test acquisition scratch before any
        // acquisition-day event is staged; on every no-acquisition day
        // all scratch/forced/pending work must already be empty.
        reset_acquisition_scratch(&mut shard);
        assert_acquisition_scratch_empty(&shard);
        // Step 2: start the fresh enabled daily frame.
        shard.daily_summary.begin_day(true);
        // Step 3: that day's pre-frontier route work. Only day zero has
        // one: exactly one forced microbiome event carrying exactly the
        // derived fixed context, no infection event, through the real
        // apply seam. Same-day clearance occurs BEFORE both the direct
        // commit helper and the deferred pending commit loop inside
        // that one call, so both commit modes observe the same
        // post-clearance state; no production hook is added to observe
        // that ordering.
        let mut apply_report = None;
        // The pinned forced event, constructed once per day at loop
        // scope so the pre-publication boundary on day zero can also
        // compare the retained production event buffer against it.
        let event = AcquisitionEvent::new_for_test(
            entity as u32,
            kind as u8,
            expected_context,
            FORCED_STREAM,
        );
        if day == 0 {
            assert_eq!(
                event.context(),
                expected_context,
                "the staged forced event carries exactly the explicit fixed context"
            );
            // Independently pin every declared event field before
            // staging: person 39, bacterium 0, the pinned stream, zero
            // metadata, and the already-pinned context.
            assert_eq!(event.person, 39, "the pinned event person");
            assert_eq!(event.bacteria, 0, "the pinned event bacterium");
            assert_eq!(event.stream, FORCED_STREAM, "the pinned event stream");
            assert_eq!(event.metadata, 0, "the pinned event metadata");
            shard.forced_microbiome_events_for_test = vec![event];
            // Clause 2 staged-input proof, immediately before apply:
            // exactly the one pinned microbiome event/context and zero
            // forced infection inputs.
            assert_eq!(
                shard.forced_microbiome_events_for_test,
                vec![event],
                "exactly the one pinned microbiome input is staged before apply"
            );
            assert!(
                shard.forced_infection_events_for_test.is_empty(),
                "no forced infection input is staged before apply"
            );
            // 8.9 premises for this leg's one measured apply: stage
            // timing and the diagnostic checksum are explicitly
            // disabled, and the commit-mode override is the leg's
            // pinned value. The checksum function's process-global
            // OnceLock is read, never reset; if it is already `true`
            // this fixture stops rather than manufacturing evidence.
            assert!(
                !shard.acquisition_stage_timing,
                "premise: acquisition stage timing is disabled for the measured apply"
            );
            assert!(
                !acquisition_diagnostic_checksum_enabled(),
                "premise: the acquisition diagnostic checksum is disabled for the measured apply"
            );
            assert_eq!(
                shard.acquisition_direct_microbiome_commit_override_for_test,
                Some(direct_commit),
                "premise: the direct/deferred commit override is the leg's pinned value"
            );
            let report = shard.apply_acquisition_events(0, apply_seed);
            // Clause 2/3 post-apply boundary, literally immediately
            // after `apply_acquisition_events` and before route capture
            // or any later phase: the forced inputs are drained by the
            // real take seam; the real event-buffer lifecycle is
            // preserved — the applied microbiome event buffer retains
            // exactly the one pinned event (the real source consumed by
            // `finish_daily_flow_frontiers`, never drained early); the
            // infection event buffer, masks, and pending acquisitions
            // are empty; every on-drug word is zero; the preaggregated
            // flag is false; all six native traversal vectors remain at
            // the literal fresh default; and the new-pair buffer
            // carries exactly this route's deferred state.
            assert!(
                shard.forced_microbiome_events_for_test.is_empty(),
                "the forced microbiome input was drained by the real take seam"
            );
            assert!(
                shard.forced_infection_events_for_test.is_empty(),
                "the forced infection input list stayed empty through apply"
            );
            assert_eq!(
                shard.microbiome_acquisition_events,
                vec![event],
                "the applied microbiome event buffer retains exactly the one pinned event"
            );
            assert!(
                shard.infection_acquisition_events.is_empty(),
                "no infection event was applied, so the infection buffer is empty"
            );
            assert!(shard.microbiome_acquisition_masks.is_empty());
            assert!(shard.pending_microbiome_acquisitions.is_empty());
            if fused_new_pair_resistance_enabled() || !survivor {
                assert!(
                    shard.microbiome_new_pairs.is_empty(),
                    "the fused route or a same-day clearance leaves no deferred new pair"
                );
            } else {
                assert_eq!(
                    shard.microbiome_new_pairs,
                    vec![microbiome_pair(
                        entity,
                        kind,
                        shard.program.bacteria_count()
                    )],
                    "the non-fused route defers exactly the survivor pair to the progress drain"
                );
            }
            // Non-vacuous on-drug emptiness at the post-apply boundary:
            // exactly zero at its real length (one word in this
            // 64-person fixture).
            let expected_on_drug_words = vec![0; shard.people.div_ceil(64)];
            assert_eq!(
                expected_on_drug_words.len(),
                1,
                "the fixed C fixture has exactly one on-drug word"
            );
            assert_eq!(
                shard.microbiome_acquisition_on_drug_words, expected_on_drug_words,
                "the on-drug word vector is exactly zero immediately after the forced apply"
            );
            assert!(!shard.microbiome_acquisition_summary_preaggregated);
            assert_native_scratch_fresh_default(&shard);
            assert_eq!(report.microbiome.events, 1, "one generated event");
            assert_eq!(report.infection.events, 0, "no infection event was staged");
            assert_eq!(
                report.microbiome_treated_events, 0,
                "the untreated target contributes no treated events"
            );
            assert_eq!(
                report.same_day_treated_microbiome_clearances, 0,
                "the untreated target contributes no treated clearances"
            );
            assert_eq!(
                report.native_full_evaluations, 0,
                "epoch zero cannot take the native full-evaluation route"
            );
            assert_eq!(report.infection_prevented, 0);
            // The complete infection generation report is exactly zero
            // on every field (no infection event was staged); the
            // microbiome generation report pins exactly one event and
            // zero on every other field, from the forced-event seam.
            let infection_generation = &report.infection;
            assert_eq!(infection_generation.groups_visited, 0);
            assert_eq!(infection_generation.envelope_candidates, 0);
            assert_eq!(infection_generation.eligible_candidates, 0);
            assert_eq!(infection_generation.base_candidates, 0);
            assert_eq!(infection_generation.correction_candidates, 0);
            assert_eq!(infection_generation.exact_probability_evaluations, 0);
            assert_eq!(infection_generation.events, 0);
            let microbiome_generation = &report.microbiome;
            assert_eq!(microbiome_generation.groups_visited, 0);
            assert_eq!(microbiome_generation.envelope_candidates, 0);
            assert_eq!(microbiome_generation.eligible_candidates, 0);
            assert_eq!(microbiome_generation.base_candidates, 0);
            assert_eq!(microbiome_generation.correction_candidates, 0);
            assert_eq!(microbiome_generation.exact_probability_evaluations, 0);
            assert_eq!(microbiome_generation.events, 1);
            assert_eq!(report.treated_baseline_clearances, 0);
            assert_eq!(report.local_persistence_incorporations_infection, 0);
            assert_eq!(report.local_persistence_incorporations_carriage, 0);
            assert_eq!(report.local_persistence_sample_hits_infection, 0);
            assert_eq!(report.local_persistence_sample_hits_carriage, 0);
            assert_eq!(
                report.checksum, 0,
                "the default-disabled diagnostic checksum path leaves an exact zero checksum"
            );
            assert_eq!(report.pair_commit_elapsed, Duration::ZERO);
            assert_eq!(report.infection_application_elapsed, Duration::ZERO);
            assert_eq!(report.infection_generation_elapsed, Duration::ZERO);
            assert_eq!(report.microbiome_generation_elapsed, Duration::ZERO);
            assert_eq!(report.microbiome_evaluation_elapsed, Duration::ZERO);
            assert_eq!(report.genotype_activation_elapsed, Duration::ZERO);
            if survivor {
                assert_eq!(
                    report.same_day_microbiome_clearances, 0,
                    "the survivor seed's target draw (the largest unit value) survives"
                );
                assert!(
                    shard.microbiomes.contains(entity, kind),
                    "the survivor is occupied immediately after apply"
                );
                assert_eq!(
                    shard.microbiomes.acquired_day(entity, kind),
                    0,
                    "a real day-zero acquisition stores day zero, not the missing sentinel"
                );
            } else {
                assert_eq!(
                    report.same_day_microbiome_clearances, 1,
                    "the clear seed's target draw (exactly 0.0) clears same-day"
                );
                assert!(
                    !shard.microbiomes.contains(entity, kind),
                    "same-day clearance leaves no target occupancy immediately after apply"
                );
            }
            apply_report = Some(apply_report_projection(&report));
            // 8.9: the owned projection repeats the raw report's exact
            // zero evidence — all six durations and the checksum. The
            // checksum is exactly zero because the disabled diagnostic
            // flag initializes it to literal 0 and both guarded update
            // sites (`if diagnostic_checksum`, rotate/XOR terms) are
            // unreachable; epoch zero also takes no native baseline
            // route, so no native report checksum can seed it either.
            let owned_report = apply_report
                .as_ref()
                .expect("the day-zero apply report projection exists");
            assert_eq!(owned_report.infection_generation_elapsed, Duration::ZERO);
            assert_eq!(owned_report.microbiome_generation_elapsed, Duration::ZERO);
            assert_eq!(owned_report.microbiome_evaluation_elapsed, Duration::ZERO);
            assert_eq!(owned_report.genotype_activation_elapsed, Duration::ZERO);
            assert_eq!(owned_report.pair_commit_elapsed, Duration::ZERO);
            assert_eq!(owned_report.infection_application_elapsed, Duration::ZERO);
            assert_eq!(
                owned_report.checksum, 0,
                "the owned projection checksum is exactly zero under the disabled diagnostic flag"
            );
        } else {
            // Later days perform no acquisition work: prove the complete
            // no-acquisition state at the equivalent pre-route boundary
            // (the day began empty after its explicit day reset).
            assert_acquisition_scratch_empty(&shard);
        }
        // Step 4: capture the row-free pre-progression projection.
        pre.push(PreProgressionProjection {
            state: capture_microbiome_route_projection(&shard, entity, kind, day),
            apply_report,
        });
        // The post-apply/pre-publication checkpoint: the native
        // traversal scratch is still the untouched fresh default (every
        // mutation call site is statically unreachable for this
        // fixture) and every on-drug word is still exactly zero.
        assert!(
            shard
                .microbiome_acquisition_on_drug_words
                .iter()
                .all(|&word| word == 0),
            "the no-write chain holds at the day {day} checkpoint"
        );
        // Steps 5-8 through the sole evidence constructor, then the
        // literal pre-publication boundary, then the evidence-gated
        // finalizer for steps 9-10.
        let (outputs, evidence) = complete_post_frontier_work(
            &mut shard,
            day,
            DayFixtureKind::DayZeroJourneys,
            0xA17E_5EED,
        );
        // The literal pre-publication boundary, immediately after
        // `complete_post_frontier_work` and before
        // `finalize_committed_day`: the deferred new-pair drain has run
        // during progression (empty in every route and leg), and the
        // production event buffer still holds the exact day-zero event —
        // it is read for attribution but intentionally remains allocated
        // until the next acquisition phase or reset, never drained
        // early. Later-day event buffers are empty. A next-day reset is
        // not drain evidence.
        assert!(
            shard.microbiome_new_pairs.is_empty(),
            "the deferred new-pair drain ran during progression on day {day}"
        );
        if day == 0 {
            assert_eq!(
                shard.microbiome_acquisition_events,
                vec![event],
                "the production event buffer still holds the exact day-zero event at the pre-publication boundary"
            );
        } else {
            assert!(
                shard.microbiome_acquisition_events.is_empty(),
                "the later-day event buffer is empty at the pre-publication boundary"
            );
        }
        let daily = finalize_committed_day(
            &mut shard,
            evidence,
            DayFixtureKind::DayZeroJourneys,
            day,
            entity,
            kind,
        );
        let (clearances, _, _, due_entries, _, _) = outputs;
        if survivor {
            if day < DUE_DAY {
                assert_eq!(clearances, 0, "no target clearance before the due day");
                assert!(
                    shard.microbiomes.contains(entity, kind),
                    "the survivor is retained on day {day}"
                );
            } else if day == DUE_DAY {
                assert_eq!(clearances, 1, "exactly one target clearance at the due day");
                assert_eq!(
                    due_entries, 1,
                    "exactly one target due entry at the due day"
                );
                assert!(
                    !shard.microbiomes.contains(entity, kind),
                    "the due-day clearance removes the survivor"
                );
            } else {
                assert_eq!(clearances, 0, "no repeat clearance after the due day");
                assert!(
                    !shard.microbiomes.contains(entity, kind),
                    "the survivor stays removed"
                );
            }
        } else {
            assert_eq!(clearances, 0, "the cleared target never reappears");
            assert_eq!(
                due_entries, 0,
                "no target due entries after same-day clearance"
            );
            assert!(!shard.microbiomes.contains(entity, kind));
        }
        progress.push(outputs);
        committed.push(daily);
    }
    // Same-day-clear day-zero pre-progression state: no target payload,
    // no wheel entry of either kind, no pending record, no maintained
    // presence/resistant contribution, and no store/normalized entry.
    if !survivor {
        let clear_pre = &pre[0].state;
        assert!(!clear_pre.occupied);
        assert_eq!(clear_pre.payload, None);
        assert!(!clear_pre.has_microbiome);
        assert_eq!(
            clear_pre.microbiomes_len, initial_route.microbiomes_len,
            "no target store-length contribution"
        );
        assert!(
            clear_pre.wheel_entries.is_empty(),
            "the complete global wheel multiset is empty in the same-day-clear day-zero pre-progression state"
        );
        assert!(
            clear_pre.pending_records.is_empty(),
            "the complete global pending queue is empty in the same-day-clear day-zero pre-progression state"
        );
        assert_eq!(
            clear_pre.maintained_presence, initial_route.maintained_presence,
            "no target maintained presence contribution"
        );
        assert_eq!(
            clear_pre.maintained_resistant_presence, initial_route.maintained_resistant_presence,
            "no target maintained resistant-count contribution"
        );
        assert!(
            !clear_pre
                .normalized_state
                .iter()
                .any(|&(entity, kind, ..)| (entity, kind) == (39, 0)),
            "no target store/normalized-state entry"
        );
    }
    DayZeroLegOutcome {
        pre,
        progress,
        committed,
    }
}

#[test]
fn current_demography_day_zero_fixed_clear_and_survivor_journeys() {
    const FORCED_STREAM: u64 = 0xA0F2_EE88_DA4D_0E57;
    const SCHEDULE_SEED: u64 = FORCED_STREAM ^ 0xA0F2_EE88_DA4D_0E55;
    // EQ-01 P2: XOR-compensated for entity 39 (identical mixer inputs as
    // the pre-adoption entity-0 seeds; pure-algebra re-derivation).
    const CLEAR_APPLY_SEED: u64 = 0xAF38_3889_9343_60B5;
    const SURVIVOR_APPLY_SEED: u64 = 0xFF92_3439_68D7_D2F5;
    const DUE_DAY: u64 = 6;
    // The independent draws use test-local keyed arithmetic with raw
    // draw bits and final f64 bits pinned exactly; no production
    // probability helper or scheduler is the oracle.
    let clear_draw_bits = splitmix64(
        CLEAR_APPLY_SEED
            ^ 0u64.wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ 39u64.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ 0u64.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ 0x3C6E_F372_FE94_F82B,
    );
    assert_eq!(
        clear_draw_bits, 0,
        "the clear seed's raw draw bits are exactly zero"
    );
    assert_eq!(
        unit_f64(clear_draw_bits).to_bits(),
        0.0f64.to_bits(),
        "the clear seed's target draw is exactly 0.0"
    );
    let survivor_draw_bits = splitmix64(
        SURVIVOR_APPLY_SEED
            ^ 0u64.wrapping_mul(0x94D0_49BB_1331_11EB)
            ^ 39u64.wrapping_mul(0xD1B5_4A32_D192_ED03)
            ^ 0u64.wrapping_mul(0x9E37_79B9_7F4A_7C15)
            ^ 0x3C6E_F372_FE94_F82B,
    );
    assert_eq!(
        survivor_draw_bits,
        u64::MAX,
        "the survivor seed's raw draw bits are all ones"
    );
    assert_eq!(
        unit_f64(survivor_draw_bits).to_bits(),
        unit_f64(u64::MAX).to_bits(),
        "the survivor seed's target draw is the largest representable unit value"
    );
    // The independent downstream schedule oracle: test-local arithmetic
    // and literal constants only.
    assert_eq!(SCHEDULE_SEED, 2, "the downstream schedule seed is pinned");
    assert_eq!(
        splitmix64(SCHEDULE_SEED),
        0x9758_35DE_1C97_56CE,
        "bit-level pin of the downstream schedule draw"
    );
    let target_survival = 0.59118973419807941f64;
    let (s5, s6) = (0.59926738477713637f64, 0.54249991988592916f64);
    assert!(
        s5 >= target_survival && s6 < target_survival,
        "the valid day-zero route clears at due day 6"
    );
    let (counterfactual_s4, counterfactual_s5) = (0.6561f64, 0.59049f64);
    assert!(
        counterfactual_s4 >= target_survival && counterfactual_s5 < target_survival,
        "the missing/constant counterfactual would clear at due day 5"
    );
    assert_ne!(
        5, DUE_DAY,
        "the missing/constant due-day-5 counterfactual is rejected"
    );

    // 8.9: the same clear/survivor direct/deferred legs with the same
    // exact premises and named equality run under the scoped fused
    // route and its scoped non-fused counterpart. Each guard is
    // thread-local and its drop restores the prior override state.
    {
        let _fused_guard = FusedRouteOverrideGuard::fused();
        assert_day_zero_journeys();
    }
    {
        let _non_fused_guard = FusedRouteOverrideGuard::non_fused();
        assert_day_zero_journeys();
    }
}

/// The four fixed day-zero legs (clear/direct, clear/deferred,
/// survivor/direct, survivor/deferred) with their complete assertions:
/// direct/deferred twin equality, the explicit day-row obligations, and
/// the survivor pre-progression lane pins. Runs under whichever scoped
/// fused-route guard the caller installed.
fn assert_day_zero_journeys() {
    const DUE_DAY: u64 = 6;
    // Four fresh single-worker CurrentDemography legs: same-day clear
    // and survivor, each through direct and deferred acquisition
    // commit.
    let clear_direct = run_day_zero_leg(false, true);
    let clear_deferred = run_day_zero_leg(false, false);
    let survivor_direct = run_day_zero_leg(true, true);
    let survivor_deferred = run_day_zero_leg(true, false);
    // Direct and deferred twins must match in complete route-neutral
    // pre-progression state, live snapshot, wheel, pending, maintained
    // projections, apply outputs, progression outputs, and all paired
    // daily/context rows.
    assert_eq!(
        clear_direct, clear_deferred,
        "clear legs: direct and deferred commit are route-neutral identical"
    );
    assert_eq!(
        survivor_direct, survivor_deferred,
        "survivor legs: direct and deferred commit are route-neutral identical"
    );

    // Explicit day-row obligations on top of twin equality.
    let program = V3ScientificProgram::from_default_store();
    let bacteria_count = clear_direct.committed[0].bacteria_counts[0].len();
    assert_eq!(
        bacteria_count,
        program.bacteria_count(),
        "every full vector length equals the program bacterium count"
    );
    for (survivor, leg) in [(false, &clear_direct), (true, &survivor_direct)] {
        if survivor {
            // The survivor's day-zero payload mask is the pinned literal
            // 0, so the resistant-presence expectation is literal 0 on
            // every C day — never derived from an observed value or a
            // production canonical predicate.
            let (mask, _, _) = leg.pre[0]
                .state
                .payload
                .expect("the survivor pair is occupied at day-zero pre-progression");
            assert_eq!(
                mask, 0,
                "the survivor's day-zero payload mask is the pinned literal 0"
            );
        }
        for (day, daily) in leg.committed.iter().enumerate() {
            let day = day as u64;
            assert_eq!(daily.epoch, day);
            assert_eq!(daily.state.entity, 39);
            assert_eq!(daily.state.kind, 0);
            let scalar = |field: DailyScalar| daily.scalars[field as usize];
            let vector = |field: DailyBacteriaCount| &daily.bacteria_counts[field as usize];
            // Exhaustively iterate every DailyBacteriaCount vector:
            // exact program bacterium length, an exact target value
            // from fixture constants/day/survivor state (never from the
            // observed row), and literal zero for every non-target
            // element — including fields whose expected target is zero.
            let retained = survivor && day < DUE_DAY;
            let expected_clearance =
                u64::from((!survivor && day == 0) || (survivor && day == DUE_DAY));
            let expected_target_counts = [
                0,
                u64::from(retained),
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                u64::from(day == 0),
                0,
                expected_clearance,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                // This bounded demography/acquisition route does not call
                // the separate pre-rule S24/S25 risk-day collector.
                0,
                0,
            ];
            assert_eq!(
                expected_target_counts.len(),
                DAILY_BACTERIA_COUNT_ORDER.len()
            );
            for (index, &field) in DAILY_BACTERIA_COUNT_ORDER.iter().enumerate() {
                let values = vector(field);
                assert_eq!(values.len(), bacteria_count);
                assert_eq!(
                    values[0], expected_target_counts[index],
                    "exact target value for count {} on day {day}",
                    field as usize
                );
                assert!(
                    values.iter().skip(1).all(|&value| value == 0),
                    "every non-target value in count {} is zero on day {day}",
                    field as usize
                );
            }
            // All eight infection-context vectors are exact all-zero
            // full-bacteria vectors on every observed C day.
            let context_vectors = [
                &daily.context.carrier,
                &daily.context.non_carrier,
                &daily.context.currently_hospitalized,
                &daily.context.currently_community,
                &daily.context.resistant_carrier,
                &daily.context.resistant_non_carrier,
                &daily.context.resistant_currently_hospitalized,
                &daily.context.resistant_currently_community,
            ];
            for values in context_vectors {
                assert_eq!(values.len(), bacteria_count);
                assert!(
                    values.iter().all(|&value| value == 0),
                    "the C fixture carries no infection-context stock on day {day}"
                );
            }
            if day == 0 {
                assert_eq!(scalar(DailyScalar::MicrobiomeAcquisitionEvents), 1);
                assert_eq!(
                    vector(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)[0],
                    1
                );
                assert_eq!(
                    vector(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)[0],
                    0
                );
                if survivor {
                    assert_eq!(scalar(DailyScalar::MicrobiomeClearanceEvents), 0);
                    assert_eq!(
                        vector(DailyBacteriaCount::MicrobiomeClearancesOffDrug)[0],
                        0
                    );
                } else {
                    assert_eq!(scalar(DailyScalar::MicrobiomeClearanceEvents), 1);
                    assert_eq!(
                        vector(DailyBacteriaCount::MicrobiomeClearancesOffDrug)[0],
                        1
                    );
                }
                assert_eq!(vector(DailyBacteriaCount::MicrobiomeClearancesOnDrug)[0], 0);
            } else {
                assert_eq!(
                    scalar(DailyScalar::MicrobiomeAcquisitionEvents),
                    0,
                    "zero target acquisition flow on day {day}"
                );
                let expected_clearance = u64::from(survivor && day == DUE_DAY);
                assert_eq!(
                    scalar(DailyScalar::MicrobiomeClearanceEvents),
                    expected_clearance,
                    "target clearance flow on day {day}"
                );
                assert_eq!(
                    vector(DailyBacteriaCount::MicrobiomeClearancesOffDrug)[0],
                    expected_clearance
                );
                assert_eq!(
                    vector(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)[0],
                    0
                );
                assert_eq!(
                    vector(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)[0],
                    0
                );
                assert_eq!(vector(DailyBacteriaCount::MicrobiomeClearancesOnDrug)[0], 0);
            }
        }
    }
    // The survivor day-zero pre-progression projection carries the live
    // snapshot with the logical day zero and exact due ownership/wheel
    // state for the lane.
    let survivor_pre = &survivor_direct.pre[0].state;
    assert!(survivor_pre.occupied);
    assert_eq!(survivor_pre.entity, 39);
    assert_eq!(survivor_pre.kind, 0);
    assert_eq!(
        survivor_pre.payload.map(|(_, _, day)| day),
        Some(0),
        "the survivor stores the logical day zero"
    );
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        assert_eq!(
            survivor_pre.clearance_due,
            Some(6),
            "the exact stored clearance due is the pinned day 6"
        );
        let later = &survivor_direct.pre[1].state;
        assert_eq!(later.clearance_due, Some(6));
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        assert_eq!(
            survivor_pre.clearance_wheel_entry_count, 1,
            "exactly one target clearance wheel entry before progression"
        );
        assert_eq!(
            survivor_pre.clearance_version,
            Some(1),
            "the first live clearance schedule version owns the wheel entry"
        );
        let clear_pre = &clear_direct.pre[0].state;
        assert_eq!(clear_pre.clearance_wheel_entry_count, 0);
        assert_eq!(clear_pre.resistance_wheel_entry_count, 0);
    }
    let clearance_entries: Vec<_> = survivor_pre
        .wheel_entries
        .iter()
        .filter(|entry| {
            entry.event == WheelEventKind::Clearance && entry.entity == 39 && entry.kind == 0
        })
        .collect();
    assert_eq!(clearance_entries.len(), 1);
    assert_eq!(
        clearance_entries[0].due, 6,
        "the real wheel projection carries the pinned clearance due"
    );
    // Post-due projections: the survivor's payload becomes an explicit
    // None after the day-6 removal (constructed without any active-only
    // accessor).
    let post_due = &survivor_direct.committed[6].state;
    assert!(!post_due.occupied);
    assert_eq!(post_due.payload, None);
    assert_eq!(survivor_direct.committed[7].state.payload, None);
}

// ------------------------------------------------------------------
// Global projections must include records outside the target pair.
// ------------------------------------------------------------------

/// The non-target wheel witness: stale, duplicate, and unexpected
/// non-target entries must stay visible in the complete global
/// duplicate-preserving wheel multiset.
#[test]
fn non_target_wheel_witness_reveals_stale_duplicate_and_unexpected_entries() {
    let (mut shard, program) = route_test_shard(4);
    let bacteria_count = program.bacteria_count();
    let stale_pair = microbiome_pair(1, 0, bacteria_count);
    let duplicate_pair = microbiome_pair(2, 1, bacteria_count);
    // Direct wheel staging through the production schedule surface
    // (test-only observation, no production change). The stale pair is
    // never occupied; the duplicate pair is scheduled at two dues. In
    // versioned lanes the stale pair carries two completely identical
    // full records (same pair, due, and version) plus one separate
    // generation, so a full-record deduplication bug cannot pass.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        shard.microbiome_clearance_wheel.schedule(stale_pair, 5, 0);
        shard.microbiome_clearance_wheel.schedule(stale_pair, 5, 0);
        shard
            .microbiome_resistance_wheel
            .schedule(duplicate_pair, 7, 0);
        shard
            .microbiome_resistance_wheel
            .schedule(duplicate_pair, 9, 0);
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(stale_pair, 5, 0, 1);
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(stale_pair, 5, 0, 1);
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(stale_pair, 5, 0, 2);
        shard
            .microbiome_resistance_wheel
            .schedule_versioned(duplicate_pair, 7, 0, 3);
        shard
            .microbiome_resistance_wheel
            .schedule_versioned(duplicate_pair, 9, 0, 4);
    }
    // The caller's target is (0, 0); the global projection must still
    // reveal every non-target entry with decoded identity and
    // multiplicity — no target filter may hide them.
    let projection = capture_microbiome_route_projection(&shard, 0, 0, 0);
    let stale_entries: Vec<_> = projection
        .wheel_entries
        .iter()
        .filter(|entry| entry.pair == stale_pair)
        .collect();
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    assert_eq!(
        stale_entries.len(),
        2,
        "exact duplicate non-target entries survive with multiplicity"
    );
    #[cfg(feature = "v3-versioned-pair-events")]
    assert_eq!(
        stale_entries.len(),
        3,
        "two identical full versioned records plus one separate generation survive with multiplicity"
    );
    assert!(
        stale_entries
            .iter()
            .all(|entry| entry.entity == 1 && entry.kind == 0 && entry.due == 5),
        "the stale non-target entries decode to their real pair and due"
    );
    assert!(stale_entries
        .iter()
        .all(|entry| entry.event == WheelEventKind::Clearance));
    let duplicate_entries: Vec<_> = projection
        .wheel_entries
        .iter()
        .filter(|entry| entry.pair == duplicate_pair)
        .collect();
    assert_eq!(
        duplicate_entries.len(),
        2,
        "distinct non-target dues survive"
    );
    assert!(
        duplicate_entries
            .iter()
            .all(|entry| entry.entity == 2 && entry.kind == 1),
        "the unexpected non-target resistance entries decode to their real pair"
    );
    assert!(duplicate_entries
        .iter()
        .all(|entry| entry.event == WheelEventKind::Resistance));
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        // The identical full projected record — every projected field
        // equal, including the version — must occur exactly twice; a
        // full-record deduplication bug fails this.
        let expected_identical = WheelEntryProjection {
            event: WheelEventKind::Clearance,
            pair: stale_pair,
            entity: 1,
            kind: 0,
            due: 5,
            version: Some(1),
            context: None,
            owner_version: None,
            scheduled_is_current: Some(false),
        };
        assert_eq!(
            stale_entries
                .iter()
                .filter(|entry| ***entry == expected_identical)
                .count(),
            2,
            "the identical full versioned record occurs exactly twice"
        );
        let expected_separate_generation = WheelEntryProjection {
            version: Some(2),
            ..expected_identical
        };
        assert_eq!(
            stale_entries
                .iter()
                .filter(|entry| ***entry == expected_separate_generation)
                .count(),
            1,
            "the separate generation for the same stale pair is present exactly once"
        );
        // Canonical order is literal and stable: the three stale records
        // differ only in version, so they sort Some(1), Some(1), Some(2).
        let versions: Vec<_> = stale_entries.iter().map(|entry| entry.version).collect();
        assert_eq!(
            versions,
            vec![Some(1), Some(1), Some(2)],
            "stale duplicate generations are preserved in canonical order"
        );
        assert_eq!(
            stale_entries[0], &expected_identical,
            "the first stale record is the identical record field-for-field"
        );
        assert_eq!(
            stale_entries[1], &expected_identical,
            "the second stale record is the identical record field-for-field"
        );
        assert_eq!(
            stale_entries[2], &expected_separate_generation,
            "the third stale record is the separate generation field-for-field"
        );
        let resistance_versions: Vec<_> = duplicate_entries
            .iter()
            .map(|entry| entry.version)
            .collect();
        assert_eq!(
            resistance_versions,
            vec![Some(3), Some(4)],
            "unexpected non-target generations are preserved"
        );
    }
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        assert!(
            stale_entries.iter().all(|entry| entry.version.is_none()),
            "non-versioned entries carry no version"
        );
    }
}

/// Decode each pair before joining ownership, resistance scheduling
/// context and the scheduled-versus-current relation. The caller's
/// target may differ from the decoded pair. Compare the complete
/// ordered vector in both cfg variants. Include a live current owner,
/// stale and superseded generations, an inactive pair, exact duplicates
/// and a contrasting caller. The insertion order exposes any sort
/// that omits a field or relies on insertion order.
#[test]
fn wheel_projection_joins_owner_context_and_proves_complete_canonical_vector() {
    let (mut shard, program) = route_test_shard(4);
    let bacteria_count = program.bacteria_count();
    let active_pair = microbiome_pair(2, 1, bacteria_count);
    let inactive_pair = microbiome_pair(3, 0, bacteria_count);
    // A well-formed per-person resistance scheduling context (generation
    // 0x5A11, not hospitalized), deliberately distinguishable from the
    // owner version (1) and from the caller target's absent state.
    #[cfg(feature = "v3-versioned-pair-events")]
    const ACTIVE_RESISTANCE_CONTEXT: u32 = 0x5A11;
    // The caller target is deliberately unoccupied with no owner state
    // and no wheel rows: any row that substituted caller state would
    // carry the caller's `None` instead of the decoded pair's joins.
    // SyntheticStress seeds bacterium 0 carriage for person 0 (offset 0
    // of the carriage stride) but never seeds bacterium 1 below person
    // 4, so `(0, 1)` is genuinely unoccupied in this fixture.
    assert!(!shard.microbiomes.contains(0, 1));
    // Independent empty-baseline proof through the wheels' own read-only
    // projections, never through the route projection under test:
    // SyntheticStress seeds no wheel entries at construction, so the
    // complete global baseline is literally empty.
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    {
        assert!(
            shard
                .microbiome_clearance_wheel
                .projected_entries_for_test()
                .is_empty(),
            "the clearance wheel baseline is independently empty"
        );
        assert!(
            shard
                .microbiome_resistance_wheel
                .projected_entries_for_test()
                .is_empty(),
            "the resistance wheel baseline is independently empty"
        );
    }
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        assert!(
            shard
                .microbiome_clearance_wheel
                .projected_entries_for_test(0)
                .is_empty(),
            "the clearance wheel baseline is independently empty"
        );
        assert!(
            shard
                .microbiome_resistance_wheel
                .projected_entries_for_test(0)
                .is_empty(),
            "the resistance wheel baseline is independently empty"
        );
    }

    // Occupy the active non-target pair through the real insertion and
    // population surfaces; the inactive pair is never occupied.
    let active_profile = shard.microbiome_genotypes.activate_mask(&program, 1, 0);
    shard
        .microbiomes
        .insert(2, 1, 0, active_profile, 0, u32::MAX);
    shard.acquisition_population.set_microbiome(1, 2, true);
    // The decoded occupied person's actual current resistance scheduling
    // context, written through the real per-person state and chosen
    // distinguishable from the owner version (1) and from the caller
    // target's absent state.
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        shard.microbiome_resistance_context_by_person[2] = ACTIVE_RESISTANCE_CONTEXT;
    }

    // Adversarial insertion order: resistance before clearance, stale
    // generations before the live ones, higher versions before lower,
    // later dues before earlier.
    #[cfg(feature = "v3-versioned-pair-events")]
    let staged = {
        shard
            .microbiome_resistance_wheel
            .schedule_versioned(active_pair, 30, 0, 7);
        shard
            .microbiome_resistance_wheel
            .schedule_versioned(inactive_pair, 45, 0, 4);
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(active_pair, 25, 0, 9);
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(inactive_pair, 40, 0, 3);
        shard
            .microbiome_clearance_wheel
            .schedule_versioned(inactive_pair, 40, 0, 3);
        // The live current-owner rows through the real production
        // schedulers: each advances the decoded pair's owner version to
        // exactly 1 and schedules generation 1.
        shard.schedule_microbiome_resistance(2, 1, 30, 0);
        shard.schedule_microbiome_clearance(2, 1, 25, 0);
        assert_eq!(shard.microbiomes.clearance_version(2, 1), 1);
        assert_eq!(shard.microbiomes.resistance_version(2, 1), 1);
        vec![
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 25,
                version: Some(1),
                context: None,
                owner_version: Some(1),
                scheduled_is_current: Some(true),
            },
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 25,
                version: Some(9),
                context: None,
                owner_version: Some(1),
                scheduled_is_current: Some(false),
            },
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 40,
                version: Some(3),
                context: None,
                owner_version: None,
                scheduled_is_current: Some(false),
            },
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 40,
                version: Some(3),
                context: None,
                owner_version: None,
                scheduled_is_current: Some(false),
            },
            WheelEntryProjection {
                event: WheelEventKind::Resistance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 30,
                version: Some(1),
                context: Some(ACTIVE_RESISTANCE_CONTEXT),
                owner_version: Some(1),
                scheduled_is_current: Some(true),
            },
            WheelEntryProjection {
                event: WheelEventKind::Resistance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 30,
                version: Some(7),
                context: Some(ACTIVE_RESISTANCE_CONTEXT),
                owner_version: Some(1),
                scheduled_is_current: Some(false),
            },
            WheelEntryProjection {
                event: WheelEventKind::Resistance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 45,
                version: Some(4),
                context: None,
                owner_version: None,
                scheduled_is_current: Some(false),
            },
        ]
    };
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    let staged = {
        const EXACT_CONTEXT: u32 = 0x5A11;
        shard
            .microbiomes
            .set_resistance_context(2, 1, EXACT_CONTEXT);
        shard
            .microbiome_resistance_wheel
            .schedule(active_pair, 30, 0);
        shard
            .microbiome_resistance_wheel
            .schedule(inactive_pair, 45, 0);
        shard
            .microbiome_clearance_wheel
            .schedule(active_pair, 25, 0);
        shard
            .microbiome_clearance_wheel
            .schedule(inactive_pair, 40, 0);
        shard
            .microbiome_clearance_wheel
            .schedule(inactive_pair, 40, 0);
        vec![
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 25,
                version: None,
                context: None,
                owner_version: None,
                scheduled_is_current: None,
            },
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 40,
                version: None,
                context: None,
                owner_version: None,
                scheduled_is_current: None,
            },
            WheelEntryProjection {
                event: WheelEventKind::Clearance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 40,
                version: None,
                context: None,
                owner_version: None,
                scheduled_is_current: None,
            },
            WheelEntryProjection {
                event: WheelEventKind::Resistance,
                pair: active_pair,
                entity: 2,
                kind: 1,
                due: 30,
                version: None,
                context: Some(EXACT_CONTEXT),
                owner_version: None,
                scheduled_is_current: None,
            },
            WheelEntryProjection {
                event: WheelEventKind::Resistance,
                pair: inactive_pair,
                entity: 3,
                kind: 0,
                due: 45,
                version: None,
                context: None,
                owner_version: None,
                scheduled_is_current: None,
            },
        ]
    };

    // The complete canonical expected vector is written independently
    // and literally above, already in the specification's complete
    // canonical order (event, pair, entity, kind, due, version,
    // context, owner_version, scheduled_is_current) — never sorted,
    // derived, or cloned through the projection's own ordering — and
    // the baseline is proven empty through the wheels' own projections,
    // never through the projection under test. The comparison is
    // against the complete actual global vector with no filtering,
    // set, deduplication, fingerprint, or aggregate.
    let expected = staged;
    let actual = capture_microbiome_route_projection(&shard, 0, 1, 0).wheel_entries;
    assert_eq!(
        actual, expected,
        "the complete global canonical wheel vector matches literally"
    );

    // Named row pins on top of the complete-vector equality: one live
    // current owner, one stale/superseded generation, one inactive
    // pair, the exact duplicates, and the explicit Boolean
    // scheduled-versus-current relation — all joined from the decoded
    // pair, never from the caller target.
    let active_rows: Vec<_> = actual
        .iter()
        .filter(|entry| entry.pair == active_pair)
        .collect();
    assert!(
        !active_rows.is_empty(),
        "the active decoded pair is present"
    );
    #[cfg(feature = "v3-versioned-pair-events")]
    {
        assert!(
            active_rows
                .iter()
                .all(|entry| entry.owner_version == Some(1)),
            "every active-pair row joins the decoded pair's current owner version, not the caller's"
        );
        assert!(
            active_rows
                .iter()
                .any(|entry| entry.scheduled_is_current == Some(true)),
            "one live current owner row carries the explicit true relation"
        );
        assert!(
            active_rows
                .iter()
                .filter(|entry| entry.scheduled_is_current == Some(false))
                .count()
                >= 2,
            "the stale/superseded generations carry the explicit false relation"
        );
        assert!(
            active_rows
                .iter()
                .filter(|entry| entry.event == WheelEventKind::Clearance)
                .all(|entry| entry.context.is_none()),
            "clearance rows never invent a resistance context"
        );
        assert!(
            active_rows
                .iter()
                .filter(|entry| entry.event == WheelEventKind::Resistance)
                .all(|entry| entry.context == Some(ACTIVE_RESISTANCE_CONTEXT)),
            "resistance rows join the decoded person's actual per-person context, never the owner version or caller state"
        );
    }
    let duplicate_rows = actual
        .iter()
        .filter(|entry| entry.pair == inactive_pair && entry.event == WheelEventKind::Clearance)
        .count();
    assert_eq!(
        duplicate_rows, 2,
        "the identical full records on the inactive pair occur exactly twice"
    );
    #[cfg(feature = "v3-versioned-pair-events")]
    assert!(
        actual
            .iter()
            .filter(|entry| entry.pair == inactive_pair)
            .all(|entry| entry.owner_version.is_none()
                && entry.context.is_none()
                && entry.scheduled_is_current == Some(false)),
        "the inactive pair's rows carry explicit None ownership/context and a false relation"
    );
}

/// Reject an encoded pair at or beyond `people * bacteria_count` before
/// calling an accessor that requires an active record. The bound uses
/// the program's runtime count. The separate test
/// `wheel_projection_decodes_through_the_runtime_bacteria_count_helper`
/// checks decoding with that count.
#[test]
#[should_panic(expected = "v3 wheel projection pair out of bounds")]
fn wheel_projection_rejects_out_of_bounds_pair_fail_closed() {
    let (mut shard, program) = route_test_shard(4);
    let bacteria_count = program.bacteria_count();
    assert!(
        bacteria_count > 0,
        "the runtime program bacteria count is nonzero before any decode"
    );
    // The first pair that is out of bounds under the exact runtime
    // count: it decodes to entity == people, which fails the shard
    // population bound before any active-only accessor.
    let invalid_pair = (shard.people * bacteria_count) as u32;
    #[cfg(not(feature = "v3-versioned-pair-events"))]
    shard
        .microbiome_clearance_wheel
        .schedule(invalid_pair, 5, 0);
    #[cfg(feature = "v3-versioned-pair-events")]
    shard
        .microbiome_clearance_wheel
        .schedule_versioned(invalid_pair, 5, 0, 1);
    let _ = capture_microbiome_route_projection(&shard, 0, 0, 0);
}

/// Both wheel projections call `decode_wheel_projection_pair` with the
/// runtime bacteria count. With count 3, pair 7 decodes to person 2
/// and bacterium 1, or `(2, 1)`. The default 42-entry roster would give
/// `(0, 7)`. This isolates the helper. The full simulation still uses
/// a fixed roster.
#[test]
fn wheel_projection_decodes_through_the_runtime_bacteria_count_helper() {
    assert_eq!(
        microbiome_pair(2, 1, 3),
        7,
        "person 2, bacterium 1 encodes as pair 7 under runtime count 3"
    );
    assert_eq!(
        decode_wheel_projection_pair(7, 3, 3),
        (2, 1),
        "the exact runtime count 3 decodes pair 7 to (person 2, bacterium 1)"
    );
    assert_eq!(
        decode_wheel_projection_pair(7, 3, BACTERIA_LIST.len()),
        (0, 7),
        "the default roster decodes the same encoded pair as (person 0, bacterium 7)"
    );
}

/// The helper's bounds validation is fail-closed with the exact
/// classification before any active-only accessor: the encoded pair
/// `9 == 3 * 3` decodes to entity == people and is rejected.
#[test]
#[should_panic(expected = "v3 wheel projection pair out of bounds")]
fn wheel_projection_decode_rejects_out_of_bounds_pair_fail_closed() {
    let _ = decode_wheel_projection_pair(9, 3, 3);
}

/// The helper rejects a zero bacteria count before any division.
#[test]
#[should_panic(expected = "v3 wheel projection requires a nonzero program bacteria count")]
fn wheel_projection_decode_rejects_zero_bacteria_count_fail_closed() {
    let _ = decode_wheel_projection_pair(0, 1, 0);
}

/// The three non-target pending/maintained witnesses: each one is
/// independently visible — no target scalar or sibling witness can stand
/// in for another.
#[test]
fn non_target_pending_and_maintained_witnesses_are_independently_visible() {
    let (mut shard, program) = route_test_shard(8);
    // Real production-shaped profiles for each pending record's exact
    // (bacterium, mask), activated through the real activation route
    // BEFORE the maintained-vector baseline, so the activation
    // bookkeeping is explicitly inside the baseline and cannot
    // contaminate the later maintained-only deltas. Production
    // activates once per pending record: the two identical shared
    // records activate the shared exact pair TWICE (two owners), the
    // one distinct record activates its exact pair exactly once.
    let shared_profile = shard.microbiome_genotypes.activate_mask(&program, 1, 1);
    let shared_profile_second = shard.microbiome_genotypes.activate_mask(&program, 1, 1);
    assert_eq!(
        shared_profile.as_u32(),
        shared_profile_second.as_u32(),
        "two pending records for one exact (bacterium, mask) activate the same live canonical profile"
    );
    let distinct_profile = shard.microbiome_genotypes.activate_mask(&program, 2, 2);
    let baseline = capture_microbiome_route_projection(&shard, 0, 0, 0);

    // Witness 1 (pending multiset): stage two completely identical
    // copies of one non-target pending record (identical in all seven
    // declared fields) plus one separate non-target record through the
    // production pending queue, so a deduplicating projection fails.
    let shared_pending = PendingMicrobiomeAcquisition {
        mask: 1,
        person: 3,
        clearance_due: 11,
        profile: shared_profile,
        bacteria: 1,
        resistance_dynamic: false,
        from_local_persistence: false,
    };
    shard.pending_microbiome_acquisitions.push(shared_pending);
    shard.pending_microbiome_acquisitions.push(shared_pending);
    shard
        .pending_microbiome_acquisitions
        .push(PendingMicrobiomeAcquisition {
            mask: 2,
            person: 5,
            clearance_due: 13,
            profile: distinct_profile,
            bacteria: 2,
            resistance_dynamic: true,
            from_local_persistence: true,
        });

    // Witness 2 (maintained presence, not resistant): commit a
    // susceptible non-target pair for bacterium 2.
    let susceptible_profile = shard.microbiome_genotypes.activate_mask(&program, 2, 0);
    shard
        .microbiomes
        .insert(4, 2, 0, susceptible_profile, 0, u32::MAX);
    shard.acquisition_population.set_microbiome(2, 4, true);

    // Witness 3 (maintained resistant presence): commit a
    // canonically-resistant non-target pair for bacterium 1.
    let resistant_mechanism = (0..program.mechanism_count())
        .find(|&mechanism| {
            (0..program.drug_count()).any(|drug| {
                program.canonical_microbiome_resistance(1, drug, 1u64 << mechanism) > 0.0
            })
        })
        .expect("a canonically resistant mechanism for bacterium one");
    let resistant_mask = 1u64 << resistant_mechanism;
    let resistant_profile = shard
        .microbiome_genotypes
        .activate_mask(&program, 1, resistant_mask);
    shard
        .microbiomes
        .insert(6, 1, resistant_mask, resistant_profile, 0, u32::MAX);
    shard.acquisition_population.set_microbiome(1, 6, true);

    let projection = capture_microbiome_route_projection(&shard, 0, 0, 0);

    // Witness 1: the complete normalized global pending multiset reveals
    // all three staged non-target records — the identical seven-field
    // record exactly twice and the separate record exactly once — with
    // every field, in canonical order, never deduplicated, never
    // filtered, never reduced to a set, checksum, fingerprint, or
    // queue-length-only assertion.
    assert_eq!(
        projection.pending_records.len(),
        3,
        "the complete projected pending multiset length is exactly three"
    );
    let expected_shared = PendingAcquisitionProjection {
        mask: 1,
        person: 3,
        clearance_due: 11,
        profile: shared_profile.as_u32(),
        bacteria: 1,
        resistance_dynamic: false,
        from_local_persistence: false,
    };
    let expected_distinct = PendingAcquisitionProjection {
        mask: 2,
        person: 5,
        clearance_due: 13,
        profile: distinct_profile.as_u32(),
        bacteria: 2,
        resistance_dynamic: true,
        from_local_persistence: true,
    };
    assert_eq!(
        projection
            .pending_records
            .iter()
            .filter(|record| **record == expected_shared)
            .count(),
        2,
        "the identical seven-field projected record occurs exactly twice"
    );
    assert_eq!(
        projection
            .pending_records
            .iter()
            .filter(|record| **record == expected_distinct)
            .count(),
        1,
        "the separate non-target record remains present exactly once"
    );
    // Canonical order (person, bacteria, mask, clearance_due, profile,
    // resistance_dynamic, from_local_persistence) is literal and stable:
    // shared person 3 sorts before distinct person 5.
    assert_eq!(
        projection.pending_records[0], expected_shared,
        "the first identical pending record compares field-for-field with the literal"
    );
    assert_eq!(
        projection.pending_records[1], expected_shared,
        "the second identical pending record compares field-for-field with the literal"
    );
    assert_eq!(
        projection.pending_records[2], expected_distinct,
        "the separate pending record remains present with every field"
    );

    // Witness 2: the maintained-presence vector moves by exactly one at
    // bacterium 2 (susceptible) and at bacterium 1 (resistant witness
    // pair) while every other entry holds the baseline.
    let mut expected_presence = baseline.maintained_presence_by_bacteria.clone();
    expected_presence[2] += 1;
    expected_presence[1] += 1;
    assert_eq!(
        projection.maintained_presence_by_bacteria, expected_presence,
        "the maintained-presence vector reveals both non-target insertions"
    );

    // Witness 3: the maintained-resistant-presence vector moves by
    // exactly one at bacterium 1 and nowhere else.
    let mut expected_resistant = baseline.maintained_resistant_presence_by_bacteria.clone();
    expected_resistant[1] += 1;
    assert_eq!(
        projection.maintained_resistant_presence_by_bacteria, expected_resistant,
        "the maintained-resistant-presence vector reveals the non-target resistant record"
    );
    assert_eq!(
        projection.maintained_resistant_presence_by_bacteria[2],
        baseline.maintained_resistant_presence_by_bacteria[2],
        "the susceptible witness pair contributes no resistant record"
    );
}

/// Order the complete pending queue by `(person, bacteria, mask,
/// clearance_due, profile, resistance_dynamic, from_local_persistence)`.
/// Production activation assigns each record its live profile ID for
/// that exact `(bacterium, mask)`. Repeating activation must return the
/// same ID, so valid rows cannot differ only in profile. Test that
/// dependency at construction, then vary each independently sortable
/// later field. Compare the complete vector against literal expected
/// rows built independently of the staged inputs.
#[test]
fn pending_projection_uses_production_profiles_and_complete_canonical_key() {
    let (mut shard, program) = route_test_shard(8);
    // Production-shaped profile IDs through the real test-visible
    // genotype/profile activation route for each record's exact
    // bacterium and mask — never arbitrary numeric guesses.
    let profile_1_1 = shard.microbiome_genotypes.activate_mask(&program, 1, 1);
    let profile_1_1_again = shard.microbiome_genotypes.activate_mask(&program, 1, 1);
    assert_eq!(
        profile_1_1.as_u32(),
        profile_1_1_again.as_u32(),
        "repeated activation of one exact (bacterium, mask) returns the same live profile"
    );
    let profile_1_2 = shard.microbiome_genotypes.activate_mask(&program, 1, 2);
    let profile_2_1 = shard.microbiome_genotypes.activate_mask(&program, 2, 1);
    assert_ne!(
        profile_1_1.as_u32(),
        profile_1_2.as_u32(),
        "distinct exact masks intern distinct canonical profiles"
    );
    // Profile IDs are local per bacterium, so no cross-bacterium ID
    // inequality exists; bacteria is already an earlier canonical key
    // field, and each record's profile below matches its exact
    // bacterium and mask through real activation.
    // Adversarial (anti-canonical) insertion order. Every record's
    // profile matches its exact bacterium/mask; the records agree on a
    // prefix of the canonical key and differ successively in every
    // independently variable later field: person, bacteria, mask,
    // clearance_due, resistance_dynamic, from_local_persistence.
    let staged = [
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 4,
            clearance_due: 11,
            profile: profile_1_1,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_2_1,
            bacteria: 2,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingMicrobiomeAcquisition {
            mask: 2,
            person: 3,
            clearance_due: 11,
            profile: profile_1_2,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 12,
            profile: profile_1_1,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1,
            bacteria: 1,
            resistance_dynamic: true,
            from_local_persistence: false,
        },
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: true,
        },
        PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
    ];
    for &record in &staged {
        shard.pending_microbiome_acquisitions.push(record);
    }
    // The complete literal canonical expected vector, written
    // independently. Within any equal `(person, bacteria, mask,
    // clearance_due)` prefix the profile is functionally fixed, so the
    // real profile values are pinned without assuming their ordering.
    let expected = vec![
        PendingAcquisitionProjection {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1.as_u32(),
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingAcquisitionProjection {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1.as_u32(),
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: true,
        },
        PendingAcquisitionProjection {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_1_1.as_u32(),
            bacteria: 1,
            resistance_dynamic: true,
            from_local_persistence: false,
        },
        PendingAcquisitionProjection {
            mask: 1,
            person: 3,
            clearance_due: 12,
            profile: profile_1_1.as_u32(),
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingAcquisitionProjection {
            mask: 2,
            person: 3,
            clearance_due: 11,
            profile: profile_1_2.as_u32(),
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingAcquisitionProjection {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: profile_2_1.as_u32(),
            bacteria: 2,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
        PendingAcquisitionProjection {
            mask: 1,
            person: 4,
            clearance_due: 11,
            profile: profile_1_1.as_u32(),
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        },
    ];
    let actual = capture_microbiome_route_projection(&shard, 0, 0, 0).pending_records;
    assert_eq!(
        actual, expected,
        "the complete global pending vector is exactly the literal canonical key order"
    );
    assert_eq!(
        actual.len(),
        staged.len(),
        "no pending record is filtered, deduplicated, or aggregated"
    );
}

/// Check the maintained presence and resistant-presence vectors
/// independently. Use separate fixtures for a pending entry alone and
/// for susceptible or resistant presence outside the target pair.
/// Build the expected vectors from direct counters before and after
/// each change. Check the exact program count and every unaffected
/// element so the projection cannot hide an unrelated update.
#[test]
fn maintained_vectors_are_independent_complete_and_exact() {
    // Fixture 1: pending-only, no maintained mutation.
    let (mut shard1, program1) = route_test_shard(8);
    let presence_baseline1: Vec<u64> = shard1.acquisition_population.microbiome_counts().collect();
    let resistant_baseline1: Vec<u64> = shard1
        .microbiome_genotypes
        .resistant_record_counts()
        .collect();
    assert_eq!(presence_baseline1.len(), program1.bacteria_count());
    assert_eq!(resistant_baseline1.len(), program1.bacteria_count());
    let pending_profile1 = shard1.microbiome_genotypes.activate_mask(&program1, 1, 0);
    shard1
        .pending_microbiome_acquisitions
        .push(PendingMicrobiomeAcquisition {
            mask: 1,
            person: 3,
            clearance_due: 11,
            profile: pending_profile1,
            bacteria: 1,
            resistance_dynamic: false,
            from_local_persistence: false,
        });
    let projection1 = capture_microbiome_route_projection(&shard1, 0, 0, 0);
    assert_eq!(
        projection1.maintained_presence_by_bacteria.len(),
        program1.bacteria_count(),
        "exact program-count presence length after the pending-only mutation"
    );
    assert_eq!(
        projection1.maintained_resistant_presence_by_bacteria.len(),
        program1.bacteria_count(),
        "exact program-count resistant length after the pending-only mutation"
    );
    assert_eq!(
        projection1.maintained_presence_by_bacteria, presence_baseline1,
        "a pending-only change moves no maintained-presence element"
    );
    assert_eq!(
        projection1.maintained_resistant_presence_by_bacteria, resistant_baseline1,
        "a pending-only change moves no maintained-resistant-presence element"
    );

    // Fixture 2: susceptible non-target maintained presence with no
    // resistant witness.
    let (mut shard2, program2) = route_test_shard(8);
    let mut presence_expected2: Vec<u64> =
        shard2.acquisition_population.microbiome_counts().collect();
    let resistant_expected2: Vec<u64> = shard2
        .microbiome_genotypes
        .resistant_record_counts()
        .collect();
    assert_eq!(presence_expected2.len(), program2.bacteria_count());
    assert_eq!(resistant_expected2.len(), program2.bacteria_count());
    let susceptible_profile = shard2.microbiome_genotypes.activate_mask(&program2, 2, 0);
    shard2
        .microbiomes
        .insert(4, 2, 0, susceptible_profile, 0, u32::MAX);
    shard2.acquisition_population.set_microbiome(2, 4, true);
    presence_expected2[2] += 1;
    let projection2 = capture_microbiome_route_projection(&shard2, 0, 0, 0);
    assert_eq!(
        projection2.maintained_presence_by_bacteria.len(),
        program2.bacteria_count(),
        "exact program-count presence length after the susceptible insertion"
    );
    assert_eq!(
        projection2.maintained_resistant_presence_by_bacteria.len(),
        program2.bacteria_count(),
        "exact program-count resistant length after the susceptible insertion"
    );
    assert_eq!(
        projection2.maintained_presence_by_bacteria, presence_expected2,
        "the susceptible insertion moves exactly presence[2] and no other element"
    );
    assert_eq!(
        projection2.maintained_resistant_presence_by_bacteria, resistant_expected2,
        "the susceptible insertion moves no resistant element anywhere"
    );

    // Fixture 3: resistant non-target maintained presence with its own
    // exact premise; the unavoidable presence delta from the resistant
    // insertion cannot replace the separate susceptible witness above.
    let (mut shard3, program3) = route_test_shard(8);
    let mut presence_expected3: Vec<u64> =
        shard3.acquisition_population.microbiome_counts().collect();
    let mut resistant_expected3: Vec<u64> = shard3
        .microbiome_genotypes
        .resistant_record_counts()
        .collect();
    assert_eq!(presence_expected3.len(), program3.bacteria_count());
    assert_eq!(resistant_expected3.len(), program3.bacteria_count());
    let resistant_mechanism = (0..program3.mechanism_count())
        .find(|&mechanism| {
            (0..program3.drug_count()).any(|drug| {
                program3.canonical_microbiome_resistance(1, drug, 1u64 << mechanism) > 0.0
            })
        })
        .expect("a canonically resistant mechanism for bacterium one");
    let resistant_mask = 1u64 << resistant_mechanism;
    let resistant_profile = shard3
        .microbiome_genotypes
        .activate_mask(&program3, 1, resistant_mask);
    shard3
        .microbiomes
        .insert(6, 1, resistant_mask, resistant_profile, 0, u32::MAX);
    shard3.acquisition_population.set_microbiome(1, 6, true);
    presence_expected3[1] += 1;
    resistant_expected3[1] += 1;
    let projection3 = capture_microbiome_route_projection(&shard3, 0, 0, 0);
    assert_eq!(
        projection3.maintained_presence_by_bacteria.len(),
        program3.bacteria_count(),
        "exact program-count presence length after the resistant insertion"
    );
    assert_eq!(
        projection3.maintained_resistant_presence_by_bacteria.len(),
        program3.bacteria_count(),
        "exact program-count resistant length after the resistant insertion"
    );
    assert_eq!(
        projection3.maintained_presence_by_bacteria, presence_expected3,
        "the resistant insertion also moves exactly presence[1] and no other element"
    );
    assert_eq!(
        projection3.maintained_resistant_presence_by_bacteria, resistant_expected3,
        "the resistant insertion moves exactly resistant[1] and no other element"
    );
}

// ------------------------------------------------------------------
// Production lifecycle with an unknown acquisition day (fixture D)
// ------------------------------------------------------------------

/// The expected evidence for one observed D day, built from the fixed day
/// and independently derived literal `R`, `H`, and initial
/// resistant-carriage values BEFORE either daily log is drained. Both the
/// immediate post-frontier projection and the drained committed row are
/// compared against this one witness.
#[derive(Debug, Clone, PartialEq)]
struct ExpectedDayWitness {
    day: u64,
    occupied: bool,
    carrier: bool,
    context: [u64; 8],
    microbiome_presence: u64,
    microbiome_resistant_presence: u64,
    number_with_any_microbiome: u64,
    microbiome_clearance_events: u64,
    clearances_off_drug_target: u64,
    infections_target: u64,
}

fn expected_day_witness(
    day: u64,
    resistance: u64,
    hospitalized: u64,
    initial_resistant_carriage: u64,
) -> ExpectedDayWitness {
    // The positive infection episode owns this carrier pair for the
    // complete 0..=10 horizon. Its due day-nine carriage event is
    // consumed without clearing, so the carrier/context stocks remain
    // stable on every observed day.
    let retained = true;
    let context = [
        1,
        0,
        hospitalized,
        1 - hospitalized,
        resistance,
        0,
        resistance * hospitalized,
        resistance * (1 - hospitalized),
    ];
    ExpectedDayWitness {
        day,
        occupied: retained,
        carrier: retained,
        context,
        microbiome_presence: u64::from(retained),
        microbiome_resistant_presence: if retained {
            initial_resistant_carriage
        } else {
            0
        },
        number_with_any_microbiome: u64::from(retained),
        microbiome_clearance_events: 0,
        clearances_off_drug_target: 0,
        infections_target: 1,
    }
}

/// The immediate post-frontier/pre-publication projection for one D
/// day, captured after progression, reconciliation, and the evaluator
/// and before summary finish or either drain: exact carriage state,
/// schedule ownership, wheel, pending, and maintained state; the
/// original record identity and all named non-carrier fields plus the
/// carrier bit; owner/back-link; the separately absent schedule-store
/// state; and complete owned stock evidence — the complete per-person
/// active-infection vector, per-bacterium slab counts and total,
/// complete owner-index records and total, total resistant infections,
/// both complete maintained microbiome vectors and totals, and all six
/// direct infection-context stock vectors.
#[derive(Debug)]
struct PostFrontierDayProjection {
    route: MicrobiomeRouteProjection,
    record: NamedInfectionRecordProjection,
    owner: PersonInfectionRef,
    owner_index: Vec<PersonInfectionRef>,
    owner_index_total: u64,
    schedule_store: Option<(u32, u32)>,
    active_above_eps_by_bacteria: Vec<u64>,
    carrier_by_bacteria: Vec<u64>,
    hospitalized_by_bacteria: Vec<u64>,
    resistant_by_bacteria: Vec<u64>,
    resistant_carrier_by_bacteria: Vec<u64>,
    resistant_hospitalized_by_bacteria: Vec<u64>,
    active_infections_by_person: Vec<u8>,
    clinically_infected_people: usize,
    treatment_tracking_roster: Vec<u32>,
    restart_tracking_roster: Vec<u32>,
    infection_slab_lengths: Vec<u64>,
    infection_record_total: u64,
    resistant_infection_total: u64,
    maintained_presence_total: u64,
    maintained_resistant_presence_total: u64,
    clearances_today: u64,
}

#[test]
fn synthetic_stress_unknown_initial_state_progresses_through_production_lifecycle() {
    let person = 0usize;
    let bacteria = 0usize;

    // One deterministic one-person SyntheticStress shard. The shard/test
    // construction seam does NOT normalize the config (normalization
    // lives in the runtime constructors only), so zero active drugs at
    // this seam genuinely creates no initial exposures; that is proven
    // below through the empty exposure list rather than assumed.
    let mut config = route_test_config(1);
    config.carriage_stride = 10_000;
    config.infection_stride = 1;
    config.active_drugs_per_treatment = 0;
    let (mut shard, program) = route_test_shard_with_program_and_config(
        Arc::new(V3ScientificProgram::from_default_store()),
        config,
        true,
        true,
    );
    shard.acquisition_events = false;
    shard.immune_clearance = false;
    shard.steady_state_clearance_replacement = false;
    shard.clinical_progression = false;
    shard.testing = false;
    shard.hospitalization = false;
    shard.microbiome_clearance = true;
    // Rebuild the dirty constructor snapshot after the last fixture
    // mutation and before the first snapshot-backed getter; the target
    // exposure proof below reads the rebuilt snapshot, and no treatment
    // activity is dirtied again before a snapshot-backed read.
    shard.treatments.rebuild_activity_snapshot();
    // Deferred carrier reconciliation is explicitly enabled for this
    // fixture — never inherited from an environment variable, a
    // process-global OnceLock, or an exchange-derived default.
    shard.deferred_carrier_reconciliation = true;
    assert!(
        shard.deferred_carrier_reconciliation,
        "deferred carrier reconciliation is explicitly enabled before day zero"
    );

    // Exactly one occupied initial pair and one original infection
    // record, both at the fixed target; complete counts and identity,
    // no search.
    assert_eq!(
        shard.microbiomes.len(),
        1,
        "exactly one occupied initial pair"
    );
    assert!(shard.microbiomes.contains(person, bacteria));
    assert_eq!(
        shard.microbiomes.acquired_day(person, bacteria),
        MISSING_MICROBIOME_ACQUISITION_DAY,
        "the pre-seeded pair has an unknown acquisition day"
    );
    let total_records: usize = shard.infections.iter().map(|slab| slab.len()).sum();
    assert_eq!(total_records, 1, "exactly one original infection record");
    let owner = shard
        .person_infections
        .find_bacteria(person, bacteria)
        .expect("the original infection owner at the fixed target");
    let record = owner.record as usize;
    assert!(shard.acquisition_population.is_infected(bacteria, person));
    assert!(
        shard
            .treatments
            .activity_exposures_for_person(person)
            .is_empty(),
        "the zero-drug seam created no current exposure"
    );
    assert!(
        shard.age_days_at_anchor_by_person[person] >= 0,
        "the target person is alive"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        None,
        "the unknown-date original infection is unscheduled"
    );

    // Capture the original infection record with named fields: owner,
    // link, back-link, slab slot/record identity, stream, entity, kind,
    // any/majority masks, level bits, baseline/effect bits, durations,
    // result fields, and every other real declared route-neutral slab
    // field. The slab record has no generation field and none is
    // invented; the schedule store is captured separately as `None`.
    let original_record = named_infection_record_projection(&shard, bacteria, record);
    assert!(
        original_record.carrier,
        "the original record starts as a carrier"
    );
    // The exact resistance schedule-call witness is no longer needed:
    // the complete wheel-entry multiset is read from the real wheel
    // projections rather than derived. (Independent recomputation of
    // the SyntheticStress person-0 draw shows the person is NOT
    // hospitalized, so no resistance schedule call ever happens for
    // this fixture's target.)

    // The independent due oracle: the literal legacy component 0 is
    // defined independently, the calendar event seed is derived with
    // test-local arithmetic, and the production conversion is checked
    // separately as agreement, never as the expected answer.
    let legacy_component = 0u32;
    let event_seed = 0xA17E_5EEDu64
        ^ (shard.global_start as u64 + person as u64).wrapping_mul(0x8EBC_6AF0_9C88_C6E3)
        ^ (bacteria as u64).wrapping_mul(0x5899_65CC_7537_4CC3)
        ^ u64::from(legacy_component).wrapping_mul(0xD6E8_FD93_3C8D_4F13)
        ^ 0xA0F2_EE88_DA4D_0E55;
    assert_eq!(
        event_seed, 0xA0F2_EE88_7B33_50B8,
        "the calendar event seed is pinned"
    );
    assert_eq!(
        microbiome_legacy_seed_acquisition_day(MISSING_MICROBIOME_ACQUISITION_DAY),
        legacy_component,
        "the production legacy conversion agrees with the independent literal 0"
    );
    let draw = splitmix64(event_seed);
    assert_eq!(
        draw, 0x6020_6B43_CEF7_3D86,
        "bit-level pin of the calendar draw"
    );
    // Test-local open-unit conversion (bit-exact), then the ln-derived
    // threshold and hazard with narrowly declared tolerances.
    let open = (((draw >> 11) + 1) as f64) * (1.0 / (((1u64 << 53) + 1) as f64));
    assert_eq!(
        open.to_bits(),
        0x3FD8_081A_D0F3_BDD0,
        "the open unit is pinned bit-exactly (decimal 0.3754946747348784)"
    );
    let threshold = -open.ln();
    assert!(
        (threshold - 0.9795109896764375).abs() <= 1e-15,
        "threshold -ln(open) within the declared 1e-15 tolerance: {threshold}"
    );
    let base_probability = 0.1f64;
    let hazard = -(-base_probability).ln_1p();
    assert!(
        (hazard - 0.10536051565782631).abs() <= 1e-16,
        "hazard -ln(1 - 0.1) within the declared 1e-16 tolerance: {hazard}"
    );
    let expected_due = (threshold / hazard).floor() as u64;
    assert_eq!(expected_due, 9, "the exact due day is 9");

    // Initialize the calendar exactly once.
    shard.initialize_microbiome_clearance_calendar(0, 0xA17E_5EED);

    let initial_resistant_carriage = shard
        .microbiome_genotypes
        .resistant_record_counts()
        .next()
        .expect("a per-bacterium resistant count for bacterium zero");
    let initial_active_infections_by_person = shard.active_infections_by_person.clone();
    assert_eq!(
        initial_active_infections_by_person,
        vec![1],
        "the complete one-person physical infection stock is pinned"
    );
    let initial_clinically_infected_people = shard.clinically_infected_people;
    let original_treatment_roster = shard.infections[bacteria]
        .treatment_tracking_records
        .clone();
    let original_restart_roster = shard.infections[bacteria].restart_tracking_records.clone();
    // Independent fixed-input oracle chain before any witness is built:
    // the SyntheticStress person-0/bacterium-0 state and the original
    // infection's R are derived from the pinned literal draw, and every
    // expected value below comes from these literals, never from an
    // observed value.
    let person_draw = splitmix64(GENOTYPE_SYNTHETIC_STATE_SEED);
    assert_eq!(
        person_draw, 0x475F_A15E_1705_F23F,
        "the person-0 SyntheticStress draw is the pinned literal"
    );
    assert_eq!(
        person_draw % 100,
        99,
        "the fixed draw takes the literal zero microbiome-mask branch"
    );
    assert_eq!(
        shard.microbiomes.mask(person, bacteria),
        0,
        "the seeded microbiome mask is the pinned literal 0"
    );
    assert_eq!(program.mechanism_count(), 46, "the pinned mechanism count");
    assert_eq!(
        person_draw.rotate_left(19) % 46,
        45,
        "the fixed draw selects mechanism 45 for the infection mask"
    );
    assert_eq!(
        ResistanceMechanism::all()[45],
        ResistanceMechanism::MutationSiderophoreUptake,
        "mechanism 45 is MutationSiderophoreUptake"
    );
    assert_eq!(
        1u64 << 45,
        0x0000_2000_0000_0000,
        "the pinned infection mask bit pattern"
    );
    assert_eq!(
        original_record.any_mask, 0x0000_2000_0000_0000,
        "the original infection any-mask is the independently derived literal"
    );
    assert_eq!(
        program.host_eligible_mechanism_mask(bacteria) & (1u64 << 45),
        1u64 << 45,
        "MutationSiderophoreUptake is host-eligible for bacterium 0"
    );
    let cefiderocol = crate::simulation::population::DRUG_SHORT_NAMES
        .iter()
        .position(|&drug| drug == "cefiderocol")
        .expect("cefiderocol is a canonical drug");
    assert!(
        program.canonical_microbiome_resistance(bacteria, cefiderocol, 1u64 << 45) > 0.0,
        "MutationSiderophoreUptake has positive cefiderocol resistance for bacterium 0"
    );
    // The independently derived literal expected R for this fixture.
    let expected_resistance = 1u64;
    assert!(
        original_record.non_carrier_flags & INFECTION_ANY_RESISTANCE != 0,
        "the original record's real resistance flag agrees with the independent literal R = 1"
    );
    assert_eq!(
        initial_resistant_carriage, 0,
        "the initial resistant carriage is the pinned literal 0"
    );
    assert!(
        !shard.care_population.is_hospitalized(person),
        "the pinned literal H is 0 at fixture start"
    );
    assert_eq!(
        initial_clinically_infected_people, 1,
        "the initial clinical-person total is the pinned literal 1"
    );
    let mut post_flags = Vec::new();
    let mut committed_days = Vec::new();
    for day in 0..=10u64 {
        // Step 1: reset and assert empty all no-acquisition scratch.
        reset_acquisition_scratch(&mut shard);
        assert_acquisition_scratch_empty(&shard);
        // Step 2: fresh enabled daily frame.
        shard.daily_summary.begin_day(true);
        // The pinned literal H holds on every observed day; the day's
        // witness is built from literal inputs only (day, 1, 0, 0).
        assert!(
            !shard.care_population.is_hospitalized(person),
            "the pinned literal H is 0 on day {day}"
        );
        let witness = expected_day_witness(day, expected_resistance, 0, 0);
        // Step 3: no pre-frontier route work on any D day.
        // Step 4: capture the row-free pre-progression projection: the
        // occupancy-tagged logical carriage projection, cfg-specific
        // schedule/version ownership, wheel, pending, and maintained
        // projections; the original record identity; and the separately
        // absent schedule state. The target is occupied with the
        // logical missing day and exact due ownership/wheel state on
        // every day 0..=10. The day-nine event is present before its due
        // progression and absent on day ten after being consumed without
        // clearing; no committed value is a pre-progression witness.
        let pre = PreProgressionProjection {
            state: capture_microbiome_route_projection(&shard, person, bacteria, day),
            apply_report: None,
        };
        assert_eq!(pre.state.entity, 0);
        assert_eq!(pre.state.kind, 0);
        assert_eq!(
            shard
                .post_infection_evaluations
                .scheduled_start_day_and_generation(person, bacteria),
            None,
            "the schedule store stays empty before, during, and after the horizon"
        );
        assert_eq!(
            shard
                .person_infections
                .find_bacteria(person, bacteria)
                .expect("the original owner is retained"),
            owner,
            "owner, link, and record identity are unchanged"
        );
        let named = named_infection_record_projection(&shard, bacteria, record);
        assert_non_carrier_record_fields_eq(&named, &original_record);
        assert!(
            named.carrier,
            "the positive episode retains the carrier bit on day {day}"
        );
        if day <= 9 {
            assert!(pre.state.occupied, "the target is retained on day {day}");
            assert_eq!(
                pre.state.payload.map(|(_, _, day)| day),
                Some(MISSING_MICROBIOME_ACQUISITION_DAY),
                "the logical missing day is retained on day {day}"
            );
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            assert_eq!(
                pre.state.clearance_due,
                Some(9),
                "the exact stored clearance due is the pinned day 9"
            );
            #[cfg(feature = "v3-versioned-pair-events")]
            {
                assert_eq!(
                    pre.state.clearance_wheel_entry_count, 1,
                    "exactly one target clearance wheel entry before the due day"
                );
                assert_eq!(
                    pre.state.clearance_version,
                    Some(1),
                    "the first live clearance schedule version owns the wheel entry"
                );
            }
            let clearance_entries: Vec<_> = pre
                .state
                .wheel_entries
                .iter()
                .filter(|entry| {
                    entry.event == WheelEventKind::Clearance && entry.entity == 0 && entry.kind == 0
                })
                .collect();
            assert_eq!(clearance_entries.len(), 1);
            assert_eq!(
                clearance_entries[0].due, 9,
                "the real wheel projection carries the pinned clearance due"
            );
            assert_eq!(
                pre.state
                    .wheel_entries
                    .iter()
                    .filter(|entry| entry.event == WheelEventKind::Resistance)
                    .count(),
                0,
                "no resistance entry exists anywhere in the complete global wheel multiset"
            );
        } else {
            assert!(
                pre.state.occupied,
                "the positive episode retains the target on day 10"
            );
            assert_eq!(
                pre.state.payload.map(|(_, _, day)| day),
                Some(MISSING_MICROBIOME_ACQUISITION_DAY),
                "the logical missing day remains after the frozen due event"
            );
            #[cfg(not(feature = "v3-versioned-pair-events"))]
            assert_eq!(
                pre.state.clearance_due,
                Some(9),
                "the compact record retains its historical due while the authoritative wheel is empty"
            );
            #[cfg(feature = "v3-versioned-pair-events")]
            assert_eq!(
                pre.state.clearance_wheel_entry_count, 0,
                "the consumed frozen event leaves no live versioned entry"
            );
            assert!(
                pre.state.wheel_entries.is_empty(),
                "the day-10 wheel is empty after the frozen due event is consumed"
            );
        }
        // Steps 5-8: frontiers, exactly one progression, configured
        // deferred reconciliation, and D's negative evaluator through
        // the sole evidence constructor.
        let (outputs, evidence) = complete_post_frontier_work(
            &mut shard,
            day,
            DayFixtureKind::UnknownInitialLifecycle,
            0xA17E_5EED,
        );
        let (clearances, _, _, _, _, _) = outputs;
        assert_eq!(
            clearances, 0,
            "the positive episode blocks carriage clearance on day {day}"
        );
        assert!(
            shard.microbiomes.contains(person, bacteria),
            "the owned carrier pair survives day {day}"
        );
        // Requirement 5: the complete no-acquisition state at the
        // literal immediate post-frontier/pre-publication boundary,
        // before route capture or finalization — D performs no
        // acquisition generation or apply on any day, so all forced
        // inputs, event buffers, pending work, on-drug words, the
        // preaggregated flag, and all six native traversal vectors must
        // still be the exact empty/fresh state.
        assert_acquisition_scratch_empty(&shard);
        // The immediate post-frontier/pre-publication projection for
        // this day, captured before summary finish or either drain.
        let (
            active_above_eps,
            carrier_stock,
            hospitalized_stock,
            resistant_stock,
            resistant_carrier_stock,
            resistant_hospitalized_stock,
            _,
            _,
        ) = shard.debug_infection_context_stocks();
        let route = capture_microbiome_route_projection(&shard, person, bacteria, day);
        let record_projection = named_infection_record_projection(&shard, bacteria, record);
        let retained_owner = shard
            .person_infections
            .find_bacteria(person, bacteria)
            .expect("the original owner is retained");
        let owner_index = (0..shard.people)
            .flat_map(|owner_person| shard.person_infections.records_for_person(owner_person))
            .collect::<Vec<_>>();
        let infection_slab_lengths = shard
            .infections
            .iter()
            .map(|slab| slab.len() as u64)
            .collect::<Vec<_>>();
        let immediate = PostFrontierDayProjection {
            // Totals come from the independent real stores, never from
            // summing the cloned vector being checked: maintained
            // presence from the real store length, resistant-maintained
            // from the real recomputed counter, infection records from
            // the real genotype-table counter. The owner-index total
            // retains its real counter.
            maintained_presence_total: shard.microbiomes.len() as u64,
            maintained_resistant_presence_total: shard
                .microbiome_genotypes
                .recomputed_resistant_record_count(&program),
            route,
            record: record_projection,
            owner: retained_owner,
            owner_index_total: shard.person_infections.len() as u64,
            owner_index,
            schedule_store: shard
                .post_infection_evaluations
                .scheduled_start_day_and_generation(person, bacteria),
            active_above_eps_by_bacteria: active_above_eps,
            carrier_by_bacteria: carrier_stock,
            hospitalized_by_bacteria: hospitalized_stock,
            resistant_by_bacteria: resistant_stock,
            resistant_carrier_by_bacteria: resistant_carrier_stock,
            resistant_hospitalized_by_bacteria: resistant_hospitalized_stock,
            active_infections_by_person: shard.active_infections_by_person.clone(),
            clinically_infected_people: shard.clinically_infected_people,
            treatment_tracking_roster: shard.infections[bacteria]
                .treatment_tracking_records
                .clone(),
            restart_tracking_roster: shard.infections[bacteria].restart_tracking_records.clone(),
            infection_record_total: shard.infection_genotypes.record_count(),
            infection_slab_lengths,
            resistant_infection_total: shard.infection_genotypes.resistant_record_count(),
            clearances_today: clearances,
        };
        // Compare the immediate projection to the day's prebuilt
        // witness before publication.
        assert_eq!(immediate.route.occupied, witness.occupied);
        assert_eq!(
            immediate.route.microbiomes_len, 1,
            "the immediate store length matches the day's phase"
        );
        assert_eq!(immediate.route.has_microbiome, witness.occupied);
        assert_eq!(
            immediate.route.person_bacteria_mask,
            u64::from(witness.occupied),
            "the per-person any-microbiome bit tracks the day's phase"
        );
        assert!(
            immediate.route.pending_records.is_empty(),
            "no pending target record on day {day}"
        );
        assert_eq!(
            immediate.route.maintained_presence, witness.microbiome_presence,
            "the maintained presence matches the witness on day {day}"
        );
        assert_eq!(
            immediate.route.maintained_resistant_presence, witness.microbiome_resistant_presence,
            "the maintained resistant presence matches the witness on day {day}"
        );
        assert_eq!(
            immediate
                .route
                .normalized_state
                .iter()
                .filter(|&&(entity, kind, ..)| (entity, kind) == (0, 0))
                .count(),
            usize::from(witness.occupied),
            "the normalized store state tracks the target pair's phase"
        );
        assert!(
            immediate
                .route
                .wheel_entries
                .iter()
                .all(|entry| entry.event == WheelEventKind::Clearance),
            "every entry in the complete global wheel multiset is a clearance entry on day {day}"
        );
        assert!(
            shard
                .microbiome_acquisition_on_drug_words
                .iter()
                .all(|&word| word == 0),
            "the no-write chain holds at the day {day} checkpoint"
        );
        assert_eq!(immediate.record.carrier, witness.carrier);
        assert_eq!(immediate.owner, owner);
        // Requirement 7: the real back-link join, not on any projection —
        // the original slab record's real `person_link` equals the same
        // day's retained owner's real `link`.
        assert_eq!(
            shard.infections[bacteria].person_link[record],
            retained_owner.link,
            "the original slab record's real person_link equals the same day's retained owner's real link on day {day}"
        );
        assert_eq!(immediate.schedule_store, None);
        assert_eq!(
            immediate.owner_index,
            vec![owner],
            "the complete owner-index stock contains only the retained original owner"
        );
        assert_eq!(immediate.owner_index_total, 1);
        assert_eq!(
            immediate.owner_index.len() as u64,
            immediate.owner_index_total,
            "the owner-index chain walk and the index's own length agree on day {day}"
        );
        // Requirement 6: all six direct infection-context stock vectors
        // with exact target values from the prebuilt independent witness
        // or pinned literals, exact lengths, every non-target zero, and
        // exact totals — never an aggregate substitute for element proof.
        for (values, target, label) in [
            (
                &immediate.active_above_eps_by_bacteria,
                witness.infections_target,
                "active-above-EPS",
            ),
            (
                &immediate.carrier_by_bacteria,
                witness.context[0],
                "carrier",
            ),
            (
                &immediate.hospitalized_by_bacteria,
                witness.context[2],
                "hospitalized",
            ),
            (
                &immediate.resistant_by_bacteria,
                expected_resistance,
                "resistant",
            ),
            (
                &immediate.resistant_carrier_by_bacteria,
                witness.context[4],
                "resistant-carrier",
            ),
            (
                &immediate.resistant_hospitalized_by_bacteria,
                witness.context[6],
                "resistant-hospitalized",
            ),
        ] {
            assert_eq!(values.len(), shard.program.bacteria_count());
            assert_eq!(values[0], target, "exact target {label} stock on day {day}");
            assert!(
                values.iter().skip(1).all(|&value| value == 0),
                "every non-target {label} stock is zero on day {day}"
            );
            assert_eq!(
                values.iter().sum::<u64>(),
                target,
                "the complete {label} stock total on day {day}"
            );
        }
        for (values, target, label) in [
            (
                &immediate.route.maintained_presence_by_bacteria,
                witness.microbiome_presence,
                "maintained presence",
            ),
            (
                &immediate.route.maintained_resistant_presence_by_bacteria,
                witness.microbiome_resistant_presence,
                "maintained resistant presence",
            ),
        ] {
            assert_eq!(values.len(), shard.program.bacteria_count());
            assert_eq!(values[0], target, "exact target {label} on day {day}");
            assert!(
                values.iter().skip(1).all(|&value| value == 0),
                "every non-target {label} value is zero on day {day}"
            );
        }
        assert_eq!(
            immediate.maintained_presence_total,
            witness.microbiome_presence
        );
        assert_eq!(
            immediate.maintained_resistant_presence_total,
            witness.microbiome_resistant_presence
        );
        let mut expected_slab_lengths = vec![0u64; shard.program.bacteria_count()];
        expected_slab_lengths[0] = 1;
        assert_eq!(
            immediate.infection_slab_lengths, expected_slab_lengths,
            "the per-bacterium infection-record stock is exactly one target record"
        );
        assert_eq!(
            immediate.infection_record_total, 1,
            "the complete infection-record stock total remains one"
        );
        assert_eq!(
            immediate.owner_index_total, immediate.infection_record_total,
            "owner-index and bacteria-slab stocks have the same exact total"
        );
        assert_eq!(
            immediate.resistant_infection_total, expected_resistance,
            "the complete resistant-infection stock equals the independent literal R = 1"
        );
        assert_eq!(
            immediate.clearances_today, 0,
            "the exact day-local transition counter"
        );
        assert_eq!(
            immediate.active_infections_by_person, initial_active_infections_by_person,
            "the complete per-person infection stock is unchanged by reconciliation on day {day}"
        );
        assert_eq!(
            immediate
                .active_infections_by_person
                .iter()
                .map(|&count| u64::from(count))
                .sum::<u64>(),
            immediate.infection_record_total,
            "the complete per-person stock totals to the complete slab stock"
        );
        assert_eq!(
            immediate.clinically_infected_people, initial_clinically_infected_people,
            "the clinical people count is unchanged by reconciliation on day {day}"
        );
        assert_eq!(
            immediate.treatment_tracking_roster, original_treatment_roster,
            "the treatment tracking roster is unchanged on day {day}"
        );
        assert_eq!(
            immediate.restart_tracking_roster, original_restart_roster,
            "the restart tracking roster is unchanged on day {day}"
        );
        let flags_after = immediate.record;
        assert_eq!(
            flags_after.non_carrier_flags, original_record.non_carrier_flags,
            "every non-carrier flag bit is preserved after day {day}"
        );
        assert!(
            flags_after.carrier,
            "the positive episode retains the carrier bit on day {day}"
        );
        post_flags.push(flags_after.carrier);
        // Steps 9-10: summary finish and the paired publish/reduce/
        // commit/drain tail through the evidence-gated finalizer.
        let daily = finalize_committed_day(
            &mut shard,
            evidence,
            DayFixtureKind::UnknownInitialLifecycle,
            day,
            person,
            bacteria,
        );
        committed_days.push((witness, daily));
    }

    // No carrier reclassification occurs while the positive episode owns
    // the pair, including after the day-nine event is consumed.
    assert_eq!(post_flags, vec![true; 11]);
    // The original record and owner persist after the complete horizon;
    // every named field, including the carrier bit, remains stable.
    assert_eq!(
        shard
            .person_infections
            .find_bacteria(person, bacteria)
            .expect("the original owner survives the horizon"),
        owner
    );
    let final_record = named_infection_record_projection(&shard, bacteria, record);
    assert!(final_record.carrier);
    assert_eq!(
        final_record.non_carrier_flags, original_record.non_carrier_flags,
        "the original non-carrier record state is exact after the horizon"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria),
        None,
        "the schedule store is still empty after the horizon"
    );

    // Exact paired rows for every observed day against the prebuilt
    // witnesses.
    let total = 1u64;
    let bacteria_count = committed_days[0].1.context.carrier.len();
    assert_eq!(
        bacteria_count,
        program.bacteria_count(),
        "every full vector length equals the program bacterium count"
    );
    let mut previous_context: Option<[u64; 8]> = None;
    for (day, (witness, daily)) in committed_days.iter().enumerate() {
        let day = day as u64;
        assert_eq!(witness.day, day);
        assert_eq!(daily.epoch, day);
        assert_eq!(daily.context.epoch, day);
        let scalar = |field: DailyScalar| daily.scalars[field as usize];
        let vector = |field: DailyBacteriaCount| &daily.bacteria_counts[field as usize];
        // Every one of the DailyBacteriaCount vectors, not selected
        // vectors, has exact program bacterium length.
        for values in daily.bacteria_counts.iter() {
            assert_eq!(values.len(), bacteria_count);
        }
        // The matching DailySummaryLog row retains target total
        // infections 1 on every observed day (days 8, 9, 10 included);
        // carrier-context assertions do not belong to that log.
        assert_eq!(vector(DailyBacteriaCount::Infections)[0], total);
        assert_eq!(scalar(DailyScalar::MicrobiomeAcquisitionEvents), 0);
        assert_eq!(
            vector(DailyBacteriaCount::MicrobiomeAcquisitionsOnDrug)[0],
            0
        );
        assert_eq!(
            vector(DailyBacteriaCount::MicrobiomeAcquisitionsOffDrug)[0],
            0
        );
        assert_eq!(vector(DailyBacteriaCount::MicrobiomeClearancesOnDrug)[0], 0);
        assert_eq!(
            scalar(DailyScalar::MicrobiomeClearanceEvents),
            witness.microbiome_clearance_events,
            "the frozen carrier has no clearance event on day {day}"
        );
        assert_eq!(
            vector(DailyBacteriaCount::MicrobiomeClearancesOffDrug)[0],
            witness.clearances_off_drug_target
        );
        assert_eq!(
            scalar(DailyScalar::NumberWithAnyBacteriaMicrobiome),
            witness.number_with_any_microbiome
        );
        assert_eq!(
            vector(DailyBacteriaCount::MicrobiomePresence)[0],
            witness.microbiome_presence
        );
        assert_eq!(
            vector(DailyBacteriaCount::MicrobiomeResistantPresence)[0],
            witness.microbiome_resistant_presence
        );
        // The committed route state is active with the logical missing
        // day throughout the positive episode.
        assert_eq!(daily.state.occupied, witness.occupied);
        if witness.occupied {
            assert_eq!(
                daily.state.payload.map(|(_, _, day)| day),
                Some(MISSING_MICROBIOME_ACQUISITION_DAY)
            );
        } else {
            assert_eq!(daily.state.payload, None);
        }
        // Every value in every acquisition/clearance count vector and
        // every one of the eight context vectors for every non-target
        // bacterium is exactly zero on every observed day; every full
        // vector length equals the program bacterium count.
        let context_values = [
            daily.context.carrier[0],
            daily.context.non_carrier[0],
            daily.context.currently_hospitalized[0],
            daily.context.currently_community[0],
            daily.context.resistant_carrier[0],
            daily.context.resistant_non_carrier[0],
            daily.context.resistant_currently_hospitalized[0],
            daily.context.resistant_currently_community[0],
        ];
        for values in daily.bacteria_counts.iter() {
            assert_eq!(values.len(), bacteria_count);
            assert!(
                values.iter().skip(1).all(|&value| value == 0),
                "every non-target value in every bacteria-count vector is zero on day {day}"
            );
        }
        for values in [
            &daily.context.carrier,
            &daily.context.non_carrier,
            &daily.context.currently_hospitalized,
            &daily.context.currently_community,
            &daily.context.resistant_carrier,
            &daily.context.resistant_non_carrier,
            &daily.context.resistant_currently_hospitalized,
            &daily.context.resistant_currently_community,
        ] {
            assert_eq!(values.len(), bacteria_count);
            assert!(
                values.iter().skip(1).all(|&value| value == 0),
                "every non-target context value is zero on day {day}"
            );
        }
        assert_eq!(
            context_values, witness.context,
            "the eight exact target context values on day {day}"
        );
        // The four production complement identities.
        assert_eq!(
            context_values[0] + context_values[1],
            total,
            "carrier + non-carrier == T on day {day}"
        );
        assert_eq!(
            context_values[2] + context_values[3],
            total,
            "hospitalized + community == T on day {day}"
        );
        assert_eq!(
            context_values[4] + context_values[5],
            expected_resistance,
            "resistant carrier + resistant non-carrier == R on day {day}"
        );
        assert_eq!(
            context_values[6] + context_values[7],
            expected_resistance,
            "resistant hospitalized + resistant community == R on day {day}"
        );
        // The derived non-resistant planes (never enum fields), proven
        // after the subtractions cannot underflow.
        assert!(context_values[4] <= context_values[0]);
        let non_resistant_carrier = context_values[0] - context_values[4];
        assert!(context_values[5] <= context_values[1]);
        let non_resistant_non_carrier = context_values[1] - context_values[5];
        let (expected_nrc, expected_nrnc) = (1 - expected_resistance, 0);
        assert_eq!(
            non_resistant_carrier, expected_nrc,
            "derived non-resistant-carrier on day {day}"
        );
        assert_eq!(
            non_resistant_non_carrier, expected_nrnc,
            "derived non-resistant-non-carrier on day {day}"
        );
        // The four direct stock-backed fields and their exact
        // transition deltas, independent of the complementary
        // arithmetic.
        let stock_backed = [
            context_values[0],
            context_values[2],
            context_values[4],
            context_values[6],
        ];
        let expected_stock: [u64; 4] = [1, 0, expected_resistance, 0];
        assert_eq!(
            stock_backed, expected_stock,
            "direct stock-backed tuple on day {day}"
        );
        if let Some(previous) = previous_context {
            let deltas: [i64; 8] =
                std::array::from_fn(|index| context_values[index] as i64 - previous[index] as i64);
            let expected_deltas: [i64; 8] = [0; 8];
            assert_eq!(
                deltas,
                expected_deltas,
                "exact day {} to day {} context deltas",
                day - 1,
                day
            );
        }
        previous_context = Some(context_values);
        // The committed projection carries the day's own store length
        // (captured at that day, never reread from the final shard).
        assert_eq!(
            daily.state.microbiomes_len, 1,
            "the committed store length matches the day's phase"
        );
    }
}

#[test]
fn day_zero_infection_schedules_exactly_one_evaluation_at_the_configured_delay() {
    let (mut shard, _program) = route_test_shard(64);
    shard.acquisition_events = true;
    let bacteria = 0usize;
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
    // The pinned fresh-route stream: its human-gate draw is exactly 0.0,
    // passing any positive reservoir probability.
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
    let report = shard.apply_acquisition_events(0, 0xA17E_5EED);
    assert_eq!(report.infection.events, 1);
    assert_eq!(report.infection_prevented, 0);
    assert_eq!(
        shard
            .post_infection_evaluations
            .scheduled_start_day_and_generation(person, bacteria)
            .map(|(start_day, _)| start_day),
        Some(0),
        "a real day-zero infection must be scheduled with start day zero"
    );
    let delay = shard.treatment_program.drug_evaluation_days().max(0) as u32;
    for day in 0..u64::from(delay) {
        assert_eq!(
            shard
                .post_infection_evaluations
                .evaluate_due(day, |_person, _start| Some(true)),
            (0, 0),
            "no evaluation before the configured delay"
        );
    }
    assert_eq!(
        shard
            .post_infection_evaluations
            .evaluate_due(u64::from(delay), |_person, start| Some(start == 0)),
        (1, 1),
        "exactly one evaluation at the configured delay, reporting start zero"
    );
    assert_eq!(
        shard
            .post_infection_evaluations
            .evaluate_due(u64::from(delay) + 1, |_person, _start| Some(true)),
        (0, 0),
        "the completed evaluation never fires twice"
    );
    shard.post_infection_evaluations.assert_invariants();
}
