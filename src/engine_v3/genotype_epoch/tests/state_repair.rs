use super::*;

// For transfers in either direction between infection and microbiome,
// filter both masks for host eligibility before taking their union.
// The transfer must preserve every eligible bit.
#[test]
fn compartment_transfer_host_sanitizes_both_compartments() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );

    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let klebsiella = route_test_bacteria_idx("klebsiella_pneumoniae");
    let omp_k35_36 = route_test_mechanism_idx(ResistanceMechanism::PorinLossOmpk35_36);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ecoli_host = program.host_eligible_mechanism_mask(escherichia_coli);
    let klebsiella_host = program.host_eligible_mechanism_mask(klebsiella);
    let invalid_bit = 1u64 << omp_k35_36;
    let eligible_a = 1u64 << ctx_m;
    let eligible_b = (0..program.mechanism_count())
        .map(|mechanism| 1u64 << mechanism)
        .find(|&bit| ecoli_host & bit != 0 && bit != eligible_a)
        .expect("E. coli needs a second host-eligible mechanism for the fixture");
    assert_eq!(ecoli_host & invalid_bit, 0);
    assert_ne!(klebsiella_host & invalid_bit, 0);

    // Case 1 (infection -> microbiome): infection carries invalid+eligible,
    // microbiome carries a distinct eligible bit.
    let case1_record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        invalid_bit | eligible_a,
        0,
    );
    insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, eligible_b);
    // Case 2 (microbiome -> infection): microbiome carries
    // invalid+eligible, infection carries a distinct eligible bit.
    let case2_record =
        push_route_test_infection(&mut shard, &program, 1, escherichia_coli, eligible_b, 0);
    insert_route_test_microbiome(
        &mut shard,
        &program,
        1,
        escherichia_coli,
        invalid_bit | eligible_a,
    );
    // Case 3 (eligible control): K. pneumoniae hosts OmpK35/36, so the bit
    // must survive the transfer into an empty microbiome.
    let case3_record =
        push_route_test_infection(&mut shard, &program, 2, klebsiella, invalid_bit, 0);
    insert_route_test_microbiome(&mut shard, &program, 2, klebsiella, 0);

    // Find seeds that trigger the (per-day ~1e-4) transfer draw for each
    // case, mirroring the draw formula in apply_activity. The transfer
    // union itself is deterministic once the draw passes.
    let transfer_probability = shard
        .resistance_program
        .compartment_transfer_probability()
        .clamp(0.0, 1.0);
    assert!(transfer_probability > 0.0);
    let timestep = 30_000u64;
    let global_start = shard.global_start;
    let find_seed = |person: usize, bacteria: usize| {
        (0u64..2_000_000)
            .find(|&candidate| {
                let draw = splitmix64(
                    candidate
                        ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                        ^ ((global_start + person) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                        ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                        ^ 0x243F_6A88_85A3_08D3,
                );
                unit_f64(draw) < transfer_probability
            })
            .expect("fixture could not find a transfer-triggering seed")
    };

    shard.apply_activity(timestep, find_seed(0, escherichia_coli));
    assert_eq!(
        shard.infections[escherichia_coli].any_mask[case1_record],
        eligible_a | eligible_b,
        "infection must gain only sanitized microbiome bits"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        eligible_a | eligible_b,
        "microbiome must gain only sanitized infection bits"
    );

    shard.apply_activity(timestep, find_seed(1, escherichia_coli));
    assert_eq!(
        shard.infections[escherichia_coli].any_mask[case2_record],
        eligible_a | eligible_b,
        "infection must gain only sanitized microbiome bits"
    );
    assert_eq!(
        shard.microbiomes.mask(1, escherichia_coli),
        eligible_a | eligible_b,
        "microbiome must drop its host-ineligible bit in the union"
    );

    shard.apply_activity(timestep, find_seed(2, klebsiella));
    assert_eq!(
        shard.infections[klebsiella].any_mask[case3_record], invalid_bit,
        "eligible control must keep its mechanism"
    );
    assert_eq!(
        shard.microbiomes.mask(2, klebsiella),
        invalid_bit,
        "eligible control mechanism must transfer into the microbiome"
    );
}

/// Selects a mechanism that is genuinely HGT-envelope-live (transferable
/// with at least one compiled donor path) but host-ineligible for
/// E. coli: blaZ (staphylococci only). Asserts the selection from the
/// actual compiled program so the fixture cannot silently go degenerate.
fn route_test_transferable_host_gap(program: &V3ScientificProgram) -> (usize, usize, u64) {
    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let bla_z = route_test_mechanism_idx(ResistanceMechanism::EnzymeBlaZ);
    let bla_z_bit = 1u64 << bla_z;
    assert!(mechanism_is_hgt_transferable(
        ResistanceMechanism::EnzymeBlaZ
    ));
    assert_eq!(
        program.host_eligible_mechanism_mask(escherichia_coli) & bla_z_bit,
        0,
        "fixture requires blaZ to be host-ineligible for E. coli"
    );
    (escherichia_coli, bla_z, bla_z_bit)
}

#[test]
fn hgt_envelope_paths_require_donor_host_eligibility() {
    let (shard, program) = reference_route_test_shard(4);
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let staph_aureus = route_test_bacteria_idx("staphylococcus_aureus");
    let paths = shard.resistance_program.hgt_envelope_paths();
    assert!(
        !paths.is_empty(),
        "fixture requires a non-empty compiled HGT envelope"
    );
    for path in paths {
        let donor = path.donor_bacteria as usize;
        let bit = 1u64 << (path.mechanism as usize);
        assert_ne!(
            program.host_eligible_mechanism_mask(donor) & bit,
            0,
            "envelope path with donor-host-ineligible mechanism: donor {} mechanism {}",
            BACTERIA_LIST[donor],
            ResistanceMechanism::all()[path.mechanism as usize].as_str()
        );
    }
    assert!(
        paths
            .iter()
            .any(|path| path.donor_bacteria as usize == staph_aureus
                && path.mechanism as usize == bla_z),
        "blaZ must remain envelope-live for a valid staphylococcal donor"
    );
    assert!(
        !paths
            .iter()
            .any(|path| path.donor_bacteria as usize == escherichia_coli
                && path.mechanism as usize == bla_z),
        "blaZ must have no E. coli donor path (host-ineligible donor)"
    );
    let _ = bla_z_bit;
}

#[test]
fn stored_infection_state_is_host_sanitized_before_activity_projection() {
    let people = 4usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    assert_ne!(
        program.host_eligible_mechanism_mask(escherichia_coli) & ctx_m_bit,
        0
    );

    // Infection any+majority carry the invalid transferable bit; the
    // microbiome is exactly the sanitized infection mask, so the union can
    // do nothing and only the stored-state repair may fire.
    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, ctx_m_bit);
    let host_mask = program.host_eligible_mechanism_mask(escherichia_coli);
    assert_eq!(
        (bla_z_bit | ctx_m_bit) & host_mask,
        ctx_m_bit,
        "fixture requires sanitized-equal compartment masks"
    );

    // Enable and seed the production-shaped HGT donor index.
    let indexed_pairs = shard
        .resistance_program
        .hgt_envelope_paths()
        .iter()
        .map(|path| (path.donor_bacteria as usize, path.mechanism as usize))
        .collect::<Vec<_>>();
    let mut index = HgtDonorIndex::new(
        people,
        program.bacteria_count(),
        program.mechanism_count(),
        indexed_pairs,
    );
    // Seed as production does: microbiome presence first, then infection.
    index.transition_microbiome(0, escherichia_coli, 0, ctx_m_bit, false);
    index.transition_infection(0, escherichia_coli, 0, bla_z_bit | ctx_m_bit, ctx_m_bit);
    shard.hgt_donor_index = Some(index);
    assert!(shard
        .hgt_donor_index
        .as_ref()
        .expect("index")
        .has_mechanism(0, escherichia_coli, ctx_m));

    shard.apply_activity(30_000, 0);

    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record], ctx_m_bit,
        "stored any_mask must be repaired even when sanitized masks are equal"
    );
    assert_eq!(
        shard.infections[escherichia_coli].majority_mask[record], ctx_m_bit,
        "stored majority_mask must be repaired and remain a subset of any"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "microbiome stored mask must stay host-valid"
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0,
        "tracker must drop the invalid bit via the raw old mask"
    );
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + ctx_m],
        1,
        "tracker must retain the eligible bit"
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(
        !index.has_mechanism(0, escherichia_coli, bla_z),
        "donor index must not expose a host-ineligible donor bit"
    );
    assert!(
        index.has_mechanism(0, escherichia_coli, ctx_m),
        "donor index must retain the eligible donor bit"
    );
}

#[test]
fn auxiliary_hgt_state_removes_invalid_bits_from_the_raw_old_mask() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);

    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, ctx_m_bit);

    // A stale auxiliary surface that already indexes the invalid bit (as
    // any pre-repair or custom-built index could): the removal delta must
    // be computed from the ACTUAL raw old mask, not from the sanitized
    // locals, or the stale presence is hidden forever.
    let mut index = HgtDonorIndex::new(
        people,
        program.bacteria_count(),
        program.mechanism_count(),
        [
            (escherichia_coli, bla_z),
            (escherichia_coli, {
                route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM)
            }),
        ],
    );
    index.transition_microbiome(0, escherichia_coli, 0, ctx_m_bit, false);
    index.transition_infection(0, escherichia_coli, 0, bla_z_bit | ctx_m_bit, ctx_m_bit);
    assert!(index.has_mechanism(0, escherichia_coli, bla_z));
    shard.hgt_donor_index = Some(index);

    shard.apply_activity(30_000, 0);

    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(
        !index.has_mechanism(0, escherichia_coli, bla_z),
        "stale donor presence for the invalid bit must be removed, not hidden"
    );
    assert!(index.has_mechanism(0, escherichia_coli, {
        route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM)
    }));
    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record], ctx_m_bit,
        "stored infection state must be repaired alongside the donor index"
    );
}

#[test]
fn stored_state_repair_does_not_depend_on_the_transfer_draw() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let host_mask = program.host_eligible_mechanism_mask(escherichia_coli);
    let second_eligible_bit = (0..program.mechanism_count())
        .map(|mechanism| 1u64 << mechanism)
        .find(|&bit| host_mask & bit != 0 && bit != ctx_m_bit)
        .expect("fixture needs a second E. coli-eligible mechanism");

    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        second_eligible_bit,
    );

    // Sanitized masks differ (CTX-M vs ErmB), so the transfer draw is
    // evaluated; pick a seed where it misses and assert the premise.
    let transfer_probability = shard
        .resistance_program
        .compartment_transfer_probability()
        .clamp(0.0, 1.0);
    assert!(transfer_probability > 0.0);
    let timestep = 30_000u64;
    let global_start = shard.global_start;
    let draw_for = |seed: u64| {
        unit_f64(splitmix64(
            seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ ((global_start) as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (escherichia_coli as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x243F_6A88_85A3_08D3,
        ))
    };
    let miss_seed = (0u64..10_000)
        .find(|&candidate| draw_for(candidate) >= transfer_probability)
        .expect("fixture could not find a transfer-missing seed");
    shard.apply_activity(timestep, miss_seed);

    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record], ctx_m_bit,
        "the invalid bit must be repaired even when the transfer draw misses"
    );
    assert_eq!(
        shard.infections[escherichia_coli].majority_mask[record], ctx_m_bit,
        "majority must be repaired alongside any"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        second_eligible_bit,
        "a missed draw must not transfer anything into the microbiome"
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0
    );
}

#[cfg(not(feature = "v3-versioned-pair-events"))]
#[test]
fn microbiome_progression_repairs_raw_state_before_scheduling() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    let (mut reference, reference_program) = route_test_shard(people);
    assert!(
        Arc::ptr_eq(&program, &reference_program)
            || program.fingerprint() == reference_program.fingerprint()
    );
    for target in [&mut shard, &mut reference] {
        reset_route_test_state(
            target,
            people,
            program.bacteria_count(),
            program.mechanism_count(),
        );
    }
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let timestep = 30_000u64;
    let seed = 42u64;

    // Raw invalid state in the candidate; clean equivalent in the reference.
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    insert_route_test_microbiome(&mut reference, &program, 0, escherichia_coli, ctx_m_bit);
    // Plant a later due + matching context in both, so without repair the
    // invalid bit would survive merely because the due event is later.
    let context = microbiome_resistance_context(shard.treatments.active_generation(0), false);
    for target in [&mut shard, &mut reference] {
        target
            .microbiomes
            .set_reversion_due(0, escherichia_coli, (timestep + 1_000) as u32);
        target
            .microbiomes
            .set_resistance_context(0, escherichia_coli, context);
    }

    let (candidate_evals, _) = shard.progress_microbiome_resistance_record(
        escherichia_coli,
        0,
        timestep,
        seed,
        0,
        false,
        true,
    );
    let (reference_evals, _) = reference.progress_microbiome_resistance_record(
        escherichia_coli,
        0,
        timestep,
        seed,
        0,
        false,
        true,
    );

    // The valid reference record is a strict no-op: no repair, no
    // reschedule, planted due retained.
    assert_eq!(
        reference.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "valid stored state must remain untouched"
    );
    assert_eq!(
        reference.microbiomes.reversion_due(0, escherichia_coli),
        (timestep + 1_000) as u32,
        "valid stored state must not be rescheduled"
    );
    assert_eq!(reference_evals, 0);

    // The repaired record reaches exactly the state a clean record with a
    // context mismatch reaches: the invalid bit cannot influence the due.
    let event_seed =
        microbiome_resistance_event_seed(seed, timestep, shard.global_start + 0, escherichia_coli);
    let expected_due = shard
        .resistance_program
        .schedule_microbiome_transition_on_or_after(
            escherichia_coli,
            ctx_m_bit,
            0,
            false,
            timestep,
            event_seed ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM,
        );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "an invalid raw bit must not change the progressed stored mask"
    );
    assert_eq!(
        shard.microbiomes.reversion_due(0, escherichia_coli),
        expected_due,
        "an invalid raw bit must not influence the due calculation"
    );
    assert_eq!(candidate_evals, 0);
    assert_ne!(
        shard.microbiomes.reversion_due(0, escherichia_coli),
        (timestep + 1_000) as u32,
        "the planted later due must be recomputed from sanitized state"
    );
    let _ = bla_z;
}

#[test]
fn new_pair_scheduling_repairs_stored_microbiome_state() {
    // Port of the independent probe: inject a compiled transferable
    // host-ineligible bit into stored state, enqueue a real
    // microbiome_new_pairs record, and drive the production outer route.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, bla_z_bit);
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        bla_z_bit,
        "fixture must start from raw invalid stored state"
    );
    shard.microbiome_new_pairs.push(microbiome_pair(
        0,
        escherichia_coli,
        program.bacteria_count(),
    ));

    shard.progress_microbiomes(30_000, 42, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        0,
        "the queued new-pair route must repair the stored microbiome state"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn versioned_repair_invalidates_stale_due_events_from_raw_state() {
    // The independent Sol/max probe: an already-due, version-matching
    // event derived from RAW state must not execute after the stored
    // state is repaired, because the repair invalidates the schedule
    // version before the due loop runs. Real outer route only.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let global_start = shard.global_start;

    // Hospitalize person 0 so the record is repaired on the dynamic-scan
    // boundary (no drug exposures, so no antibiotic clearance path), then
    // stabilize the person's resistance context so the context-change
    // reschedule cannot invalidate the planted event first — the probe
    // isolates the repair's own schedule invalidation.
    shard.care_population.admit(0, 0);
    let stable_context = microbiome_resistance_context(shard.treatments.active_generation(0), true);
    shard.microbiome_resistance_context_by_person[0] = stable_context;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    // Skip the first-day calendar pass so the probe isolates the
    // dynamic-scan repair and the versioned due loop.
    shard.microbiome_resistance_initialized = true;

    // Decisive seed: the sanitized next transition is strictly after T,
    // while the stale planted event's transition removes the eligible
    // bit. Both properties are asserted, not assumed.
    let seed = (0u64..100_000)
        .find(|&candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                global_start + 0,
                escherichia_coli,
            );
            let sanitized_due = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    true,
                    timestep,
                    event_seed,
                );
            let stale_transition = shard.resistance_program.scheduled_microbiome_transition(
                escherichia_coli,
                ctx_m_bit,
                0,
                true,
                event_seed ^ 0x082E_FA98_EC4E_6C89,
            );
            u64::from(sanitized_due) > timestep + 1 && stale_transition.any_mask == 0
        })
        .expect("fixture could not find a decisive stale-version seed");

    // Plant an already-due, currently version-matching event at T,
    // mirroring a schedule derived from the raw/corrupt state.
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    let version = shard
        .microbiomes
        .replace_resistance_schedule(0, escherichia_coli);
    shard.microbiome_resistance_wheel.schedule_versioned(
        pair,
        timestep as u32,
        timestep,
        version.value,
    );

    shard.progress_microbiomes(timestep, seed, 0);

    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the stale due event must not execute after repair: the eligible \
         bit is retained at T because its sanitized due is later"
    );
    // Canonical profile retention: the stored profile is exactly the
    // canonical profile for the sanitized mask.
    let canonical = shard
        .microbiome_genotypes
        .activate_mask(&program, escherichia_coli, ctx_m_bit);
    assert_eq!(
        shard.microbiomes.mask_profile(0, escherichia_coli).1,
        canonical,
        "the stored canonical microbiome profile must match the sanitized mask"
    );
    // Old-event invalidation: the planted version no longer matches.
    assert!(
        !shard
            .microbiomes
            .resistance_version_matches(0, escherichia_coli, version.value),
        "the planted event's version must be invalidated by the repair"
    );
    // Replacement scheduling from sanitized state: the deferred dirty
    // mark is present now and is drained by the next day's reschedule,
    // with the eligible bit still retained (the sanitized due is later
    // than T+1 by seed choice).
    assert!(
        shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "a deferred replacement reschedule must be queued for the repaired pair"
    );
    shard.progress_microbiomes(timestep + 1, seed, 0);
    assert!(
        !shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "the deferred reschedule must drain on the next day"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the eligible bit must survive the deferred reschedule from sanitized state"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn versioned_repair_purges_stale_wheel_entries_on_version_wrap() {
    // Port of the independent wrap probe: versions reserve zero and wrap
    // u16::MAX -> 1, so a stale version-1 wheel entry becomes current
    // again when the repair's invalidation wraps unless the wheel is
    // purged synchronously.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let global_start = shard.global_start;

    shard.care_population.admit(0, 0);
    let stable_context = microbiome_resistance_context(shard.treatments.active_generation(0), true);
    shard.microbiome_resistance_context_by_person[0] = stable_context;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    shard.microbiome_resistance_initialized = true;

    let seed = (0u64..100_000)
        .find(|&candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                global_start + 0,
                escherichia_coli,
            );
            let sanitized_due = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    true,
                    timestep,
                    event_seed,
                );
            let stale_transition = shard.resistance_program.scheduled_microbiome_transition(
                escherichia_coli,
                ctx_m_bit,
                0,
                true,
                event_seed ^ 0x082E_FA98_EC4E_6C89,
            );
            u64::from(sanitized_due) > timestep && stale_transition.any_mask == 0
        })
        .expect("fixture could not find a decisive wrap seed");

    // Advance the record to u16::MAX, then plant a stale version-1 event
    // due at T: the repair's invalidation wraps MAX -> 1, which would
    // resurrect this entry unless the wheel is purged.
    while !shard
        .microbiomes
        .resistance_version_matches(0, escherichia_coli, u16::MAX)
    {
        shard
            .microbiomes
            .replace_resistance_schedule(0, escherichia_coli);
    }
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    shard
        .microbiome_resistance_wheel
        .schedule_versioned(pair, timestep as u32, timestep, 1);

    shard.progress_microbiomes(timestep, seed, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the wrapped stale version-1 event must be purged, not executed"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn versioned_reschedule_installs_one_replacement_without_dirty_mark() {
    // The immediate-scheduling boundary must invalidate, repair, and
    // install exactly one replacement derived from sanitized state, with
    // no leftover dirty mark for a later redundant reschedule.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let seed = 42u64;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());

    shard.reschedule_versioned_microbiome_pair(0, escherichia_coli, timestep, seed);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the direct versioned-reschedule boundary must repair stored state"
    );
    assert!(
        !shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "an immediate replacement must leave no redundant dirty mark"
    );
    // Exactly one replacement derived from sanitized state: compute the
    // expected due with the same stream and take it from the wheel.
    let event_seed =
        microbiome_resistance_event_seed(seed, timestep, shard.global_start + 0, escherichia_coli)
            ^ MICROBIOME_RESISTANCE_CONTEXT_SCHEDULE_STREAM;
    let expected_due = shard
        .resistance_program
        .schedule_microbiome_transition_on_or_after(
            escherichia_coli,
            ctx_m_bit,
            0,
            false,
            timestep,
            event_seed,
        );
    assert_ne!(
        expected_due,
        u32::MAX,
        "fixture requires a real replacement due (not the unscheduled sentinel)"
    );
    // The hierarchical wheel cascades only on sequentially advanced days
    // (the production due loop advances every day), so take the days from
    // the reschedule day through the expected due in order.
    let mut events_at_due = 0usize;
    let mut due_events = Vec::new();
    for day in timestep..=u64::from(expected_due) {
        shard
            .microbiome_resistance_wheel
            .take_due(day, &mut due_events);
        if day == u64::from(expected_due) {
            events_at_due = due_events
                .iter()
                .copied()
                .filter(|event| microbiome_due_pair(*event) == pair)
                .count();
        }
    }
    assert_eq!(
        events_at_due, 1,
        "exactly one replacement event derived from sanitized state must be scheduled"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn static_due_entry_skips_event_when_repair_invalidates_it() {
    // Port of the independent probe: a planted, currently version-matching
    // event is ADMITTED before the due-entry repair runs. When the repair
    // changes invalid state, the raw-derived event must be dropped (no
    // transition) and exactly one sanitized replacement installed. Static
    // fixture: not hospitalized, not treated, stable context.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let global_start = shard.global_start;

    let stable_context =
        microbiome_resistance_context(shard.treatments.active_generation(0), false);
    shard.microbiome_resistance_context_by_person[0] = stable_context;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    shard.microbiome_resistance_initialized = true;

    // Decisive seed: the sanitized replacement due (due-entry next-due
    // stream) is later than T, while consuming the stale admitted event
    // at T removes CTX-M. Both are asserted by the fixture choice.
    let seed = (0u64..100_000)
        .find(|&candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                global_start + 0,
                escherichia_coli,
            );
            let sanitized_due = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    false,
                    timestep,
                    event_seed ^ 0x4528_21E6_38D0_1377,
                );
            let stale_transition = shard.resistance_program.scheduled_microbiome_transition(
                escherichia_coli,
                ctx_m_bit,
                0,
                false,
                event_seed ^ 0x082E_FA98_EC4E_6C89,
            );
            u64::from(sanitized_due) > timestep && stale_transition.any_mask == 0
        })
        .expect("fixture could not find a decisive admitted-event seed");

    // Plant a currently version-matching event due at T (derived from the
    // raw state).
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    let version = shard
        .microbiomes
        .replace_resistance_schedule(0, escherichia_coli);
    shard.microbiome_resistance_wheel.schedule_versioned(
        pair,
        timestep as u32,
        timestep,
        version.value,
    );

    shard.progress_microbiomes(timestep, seed, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the admitted raw-derived event must be dropped, not executed"
    );
    assert!(
        !shard
            .microbiomes
            .resistance_version_matches(0, escherichia_coli, version.value),
        "the admitted event's version must be invalidated by the repair"
    );
    assert!(
        !shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "an immediate replacement must leave no residual dirty mark"
    );
    // Exactly one sanitized replacement at the formula-computed due,
    // honoring the wheel's sequential day-advance contract. The due-at-T
    // policy schedules from T+1, so the expectation uses the same
    // first_day.
    let event_seed =
        microbiome_resistance_event_seed(seed, timestep, global_start + 0, escherichia_coli)
            ^ 0x4528_21E6_38D0_1377;
    let expected_due = shard
        .resistance_program
        .schedule_microbiome_transition_on_or_after(
            escherichia_coli,
            ctx_m_bit,
            0,
            false,
            timestep.saturating_add(1),
            event_seed,
        );
    let mut events_at_due = 0usize;
    let mut due_events = Vec::new();
    for day in timestep..=u64::from(expected_due) {
        shard
            .microbiome_resistance_wheel
            .take_due(day, &mut due_events);
        if day == u64::from(expected_due) {
            events_at_due = due_events
                .iter()
                .copied()
                .filter(|event| microbiome_due_pair(*event) == pair)
                .count();
        }
    }
    assert_eq!(
        events_at_due, 1,
        "exactly one sanitized replacement must be installed"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn static_due_repair_never_strands_same_day_replacement() {
    // Port of the independent wrap-timing probe: when the sanitized
    // replacement formula would return exactly T, inserting into T's
    // already-drained level-0 bucket strands the replacement until bucket
    // wrap. The policy schedules the dropped raw-derived event's
    // replacement on or after T+1 (normal next-due stream from T+1), so
    // the replacement is delivered at its real due. The outer route is
    // driven once; take_due(T) is never called again.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let global_start = shard.global_start;

    let stable_context =
        microbiome_resistance_context(shard.treatments.active_generation(0), false);
    shard.microbiome_resistance_context_by_person[0] = stable_context;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    shard.microbiome_resistance_initialized = true;

    // Decisive seed: (a) the old first_day=T formula returns exactly T
    // (the stranding case); (b) the T+1 policy's due lands before the
    // 256-day level-0 bucket wrap, so delivery at its due proves it was
    // not stranded; (c) the stale admitted transition would remove CTX-M.
    let (seed, policy_due) = (0u64..2_000_000)
        .find_map(|candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                global_start + 0,
                escherichia_coli,
            ) ^ 0x4528_21E6_38D0_1377;
            let due_at_t = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    false,
                    timestep,
                    event_seed,
                );
            let due_after_t = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    false,
                    timestep.saturating_add(1),
                    event_seed,
                );
            let stale_transition = shard.resistance_program.scheduled_microbiome_transition(
                escherichia_coli,
                ctx_m_bit,
                0,
                false,
                microbiome_resistance_event_seed(
                    candidate,
                    timestep,
                    global_start + 0,
                    escherichia_coli,
                ) ^ 0x082E_FA98_EC4E_6C89,
            );
            if u64::from(due_at_t) == timestep
                && u64::from(due_after_t) > timestep
                && u64::from(due_after_t) < timestep + 256
                && stale_transition.any_mask == 0
            {
                Some((candidate, due_after_t))
            } else {
                None
            }
        })
        .expect("fixture could not find a decisive due-at-T seed");

    // Plant a currently version-matching event due at T (derived from the
    // raw state).
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    let version = shard
        .microbiomes
        .replace_resistance_schedule(0, escherichia_coli);
    shard.microbiome_resistance_wheel.schedule_versioned(
        pair,
        timestep as u32,
        timestep,
        version.value,
    );

    shard.progress_microbiomes(timestep, seed, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the admitted raw-derived event must be dropped, not executed"
    );

    // Sequentially advance the wheel from T+1 to the policy due (never
    // touching T's bucket again): exactly one replacement must be
    // delivered at its due — not stranded in the drained bucket.
    let mut events_at_due = 0usize;
    let mut due_events = Vec::new();
    for day in (timestep + 1)..=u64::from(policy_due) {
        shard
            .microbiome_resistance_wheel
            .take_due(day, &mut due_events);
        if day == u64::from(policy_due) {
            events_at_due = due_events
                .iter()
                .copied()
                .filter(|event| microbiome_due_pair(*event) == pair)
                .count();
        }
    }
    assert_eq!(
        events_at_due, 1,
        "the sanitized replacement must be delivered at its due, not stranded"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn static_due_repair_unschedules_terminal_day_replacement() {
    // The outer route takes T exactly once. At the last schedulable day,
    // the admitted raw-derived event is dropped after repair and the
    // normal T+1 replacement sample is explicitly UNSCHEDULED: there is
    // no representable future day, so no event may be backdated into T's
    // already-drained bucket.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = u64::from(u32::MAX - 1);
    let global_start = shard.global_start;

    let stable_context =
        microbiome_resistance_context(shard.treatments.active_generation(0), false);
    shard.microbiome_resistance_context_by_person[0] = stable_context;
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    shard.microbiome_resistance_initialized = true;

    let seed = (0u64..100_000)
        .find(|&candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                global_start,
                escherichia_coli,
            );
            shard
                .resistance_program
                .scheduled_microbiome_transition(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    false,
                    event_seed ^ 0x082E_FA98_EC4E_6C89,
                )
                .any_mask
                == 0
        })
        .expect("fixture could not find a decisive terminal admitted-event seed");

    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
    let admitted_version = shard
        .microbiomes
        .replace_resistance_schedule(0, escherichia_coli);
    shard.microbiome_resistance_wheel.schedule_versioned(
        pair,
        timestep as u32,
        timestep,
        admitted_version.value,
    );
    assert_eq!(shard.microbiome_resistance_wheel.pair_entry_count(pair), 1);

    let expected_due = shard
        .resistance_program
        .schedule_microbiome_transition_on_or_after(
            escherichia_coli,
            ctx_m_bit,
            0,
            false,
            timestep.saturating_add(1),
            microbiome_resistance_event_seed(seed, timestep, global_start, escherichia_coli)
                ^ 0x4528_21E6_38D0_1377,
        );
    assert_eq!(
        expected_due,
        u32::MAX,
        "no schedulable day exists for the terminal replacement"
    );

    let (_, mechanism_evaluations, _, _, _, _) = shard.progress_microbiomes(timestep, seed, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the stale admitted transition must be dropped rather than removing CTX-M"
    );
    assert!(
        shard.microbiomes.resistance_version_matches(
            0,
            escherichia_coli,
            admitted_version.value.wrapping_add(2),
        ),
        "repair invalidation and replacement ownership must each advance the version"
    );
    assert!(!shard.microbiome_resistance_dirty_pairs.contains(&pair));
    assert_eq!(
        shard.microbiome_resistance_wheel.pair_entry_count(pair),
        0,
        "terminal replacement must leave no hidden entry in any wheel bucket"
    );
    assert_eq!(
        mechanism_evaluations, 0,
        "repair must drop the stale admitted transition without evaluating it"
    );
}

#[test]
fn fused_route_override_is_thread_local_and_restores_ambient() {
    use std::sync::{Arc, Barrier};

    let ambient = fused_new_pair_resistance_enabled();
    let barrier = Arc::new(Barrier::new(2));
    let child_barrier = Arc::clone(&barrier);
    let child = std::thread::spawn(move || {
        let ambient_before = fused_new_pair_resistance_enabled();
        let during = {
            let _guard = FusedRouteOverrideGuard::fused();
            child_barrier.wait();
            let during = fused_new_pair_resistance_enabled();
            child_barrier.wait();
            during
        };
        let ambient_after = fused_new_pair_resistance_enabled();
        (ambient_before, during, ambient_after)
    });

    let parent_during = {
        let _guard = FusedRouteOverrideGuard::non_fused();
        barrier.wait();
        let during = fused_new_pair_resistance_enabled();
        barrier.wait();
        during
    };
    let parent_after = fused_new_pair_resistance_enabled();
    let (child_before, child_during, child_after) =
        child.join().expect("route-isolation probe thread panicked");

    assert!(!parent_during);
    assert!(child_during);
    assert_eq!(parent_after, ambient);
    assert_eq!(child_before, ambient);
    assert_eq!(child_after, ambient);
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn nonfused_new_pair_repair_does_not_reschedule_twice() {
    // Under the non-fused route the queue scheduler installs the sole
    // replacement directly. As in the independent probe, require repair
    // to leave no dirty mark that could trigger a second install.
    // A drop guard restores the thread-local route override even on panic,
    // so the override cannot affect another test thread.
    let _guard = FusedRouteOverrideGuard::non_fused();
    assert!(!fused_new_pair_resistance_enabled());
    let outcome = std::panic::catch_unwind(|| {
        let people = 4usize;
        let (mut shard, program) = route_test_shard(people);
        reset_route_test_state(
            &mut shard,
            people,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
        let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
        let ctx_m_bit = 1u64 << ctx_m;
        let timestep = 30_000u64;
        insert_route_test_microbiome(
            &mut shard,
            &program,
            0,
            escherichia_coli,
            bla_z_bit | ctx_m_bit,
        );
        shard.microbiome_resistance_initialized = true;
        let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
        shard.microbiome_new_pairs.push(pair);

        shard.progress_microbiomes(timestep, 42, 0);

        assert_eq!(
            shard.microbiomes.mask(0, escherichia_coli),
            ctx_m_bit,
            "the non-fused queued route must repair stored state"
        );
        assert!(
            shard
                .microbiomes
                .resistance_version_matches(0, escherichia_coli, 2),
            "version 2 = invalidation (1) + sole replacement install (2)"
        );
        assert!(
            !shard
                .microbiomes
                .resistance_version_matches(0, escherichia_coli, 3),
            "version 3 would prove a redundant dirty-drain reinstall"
        );
        assert!(
            !shard.microbiome_resistance_dirty_pairs.contains(&pair),
            "no residual dirty mark may remain after the direct install"
        );
        // Strongest honest single-replacement observable: exactly one
        // wheel event for the pair at the non-fused branch's
        // formula-computed due (plain stream for a static person),
        // honoring the wheel's sequential day-advance contract.
        let expected_due = shard
            .resistance_program
            .schedule_microbiome_transition_on_or_after(
                escherichia_coli,
                ctx_m_bit,
                0,
                false,
                timestep,
                microbiome_resistance_event_seed(
                    42,
                    timestep,
                    shard.global_start + 0,
                    escherichia_coli,
                ),
            );
        let mut events_at_due = 0usize;
        let mut due_events = Vec::new();
        for day in timestep..=u64::from(expected_due) {
            shard
                .microbiome_resistance_wheel
                .take_due(day, &mut due_events);
            if day == u64::from(expected_due) {
                events_at_due = due_events
                    .iter()
                    .copied()
                    .filter(|event| microbiome_due_pair(*event) == pair)
                    .count();
            }
        }
        assert_eq!(
            events_at_due, 1,
            "exactly one replacement event may exist for the repaired pair"
        );
    });
    if let Err(payload) = outcome {
        std::panic::resume_unwind(payload);
    }
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn construction_repair_is_owned_by_calendar_initialization() {
    // Port of the independent probe: construction repair invalidates but
    // leaves no dirty mark; the subsequent calendar initialization owns
    // and installs the sole replacement; outer progression must not
    // reinstall. Production calls are sequenced manually (construction
    // with invalid initial state cannot be produced through
    // GenotypeShard::new after SyntheticStress was constrained).
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let timestep = 30_000u64;
    let seed = (0u64..100_000)
        .find(|&candidate| {
            let event_seed = microbiome_resistance_event_seed(
                candidate,
                timestep,
                shard.global_start + 0,
                escherichia_coli,
            );
            let calendar_due = shard
                .resistance_program
                .schedule_microbiome_transition_on_or_after(
                    escherichia_coli,
                    ctx_m_bit,
                    0,
                    false,
                    timestep,
                    event_seed,
                );
            u64::from(calendar_due) > timestep
        })
        .expect("fixture requires a calendar due later than T");
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());

    // Production sequence: construction repair, calendar initialization
    // (owns the sole replacement), then the first outer progression.
    shard.repair_initial_stored_state();
    assert!(
        !shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "construction repair must leave no dirty mark for the calendar owner"
    );
    shard.initialize_microbiome_resistance_calendar(timestep, seed);
    shard.progress_microbiomes(timestep, seed, 0);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "construction + calendar + progression must repair stored state"
    );
    assert!(
        shard
            .microbiomes
            .resistance_version_matches(0, escherichia_coli, 2),
        "version 2 = construction invalidation (1) + calendar install (2)"
    );
    assert!(
        !shard
            .microbiomes
            .resistance_version_matches(0, escherichia_coli, 3),
        "version 3 would prove a redundant dirty-drain reinstall"
    );
    assert!(
        !shard.microbiome_resistance_dirty_pairs.contains(&pair),
        "no residual dirty mark may remain after calendar installation"
    );
    // Exactly one logical replacement at the calendar-computed due.
    let calendar_due = shard
        .resistance_program
        .schedule_microbiome_transition_on_or_after(
            escherichia_coli,
            ctx_m_bit,
            0,
            false,
            timestep,
            microbiome_resistance_event_seed(
                seed,
                timestep,
                shard.global_start + 0,
                escherichia_coli,
            ),
        );
    let mut events_at_due = 0usize;
    let mut due_events = Vec::new();
    for day in timestep..=u64::from(calendar_due) {
        shard
            .microbiome_resistance_wheel
            .take_due(day, &mut due_events);
        if day == u64::from(calendar_due) {
            events_at_due = due_events
                .iter()
                .copied()
                .filter(|event| microbiome_due_pair(*event) == pair)
                .count();
        }
    }
    assert_eq!(
        events_at_due, 1,
        "exactly one calendar-owned replacement may exist for the pair"
    );
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn repair_helper_valid_state_is_a_pure_no_op() {
    // Helper-level valid-state guard (calendar/reschedule callers
    // legitimately schedule valid records, so this goes straight to the
    // helper): a valid pair with a planted versioned wheel event must be
    // returned untouched in both scheduling modes — false result, same
    // mask/profile/version/event, no dirty mark, and no RNG consumed
    // (the helper has no RNG source at all).
    for mode in [
        MicrobiomeRepairSchedule::CallerInstallsImmediate,
        MicrobiomeRepairSchedule::DirtyDrainDeferred,
        MicrobiomeRepairSchedule::OwnedByCalendarInitialization,
    ] {
        let people = 4usize;
        let (mut shard, program) = route_test_shard(people);
        reset_route_test_state(
            &mut shard,
            people,
            program.bacteria_count(),
            program.mechanism_count(),
        );
        let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
        let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
        insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, ctx_m_bit);
        let pair = microbiome_pair(0, escherichia_coli, program.bacteria_count());
        let version = shard
            .microbiomes
            .replace_resistance_schedule(0, escherichia_coli);
        shard
            .microbiome_resistance_wheel
            .schedule_versioned(pair, 30_100, 30_000, version.value);
        let (mask_before, profile_before) = shard.microbiomes.mask_profile(0, escherichia_coli);

        let repaired = repair_microbiome_stored_record(
            &program,
            &mut shard.microbiomes,
            &mut shard.microbiome_genotypes,
            &mut shard.hgt_donor_index,
            &shard.acquisition_population,
            0,
            escherichia_coli,
            mode,
            &mut shard.microbiome_resistance_wheel,
            &mut shard.microbiome_resistance_dirty_pairs,
        );

        assert!(!repaired, "a valid record must be a pure no-op");
        assert_eq!(
            shard.microbiomes.mask_profile(0, escherichia_coli),
            (mask_before, profile_before),
            "mask/profile must be untouched for a valid record"
        );
        assert!(
            shard
                .microbiomes
                .resistance_version_matches(0, escherichia_coli, version.value),
            "a valid record must keep its schedule version"
        );
        assert!(
            !shard.microbiome_resistance_dirty_pairs.contains(&pair),
            "a valid record must not enqueue dirty work"
        );
        let mut due_events = Vec::new();
        shard
            .microbiome_resistance_wheel
            .take_due(30_100, &mut due_events);
        assert!(
            due_events
                .iter()
                .copied()
                .any(|event| microbiome_due_pair(event) == pair),
            "the planted event must survive a valid-record repair call"
        );
    }
}

#[cfg(feature = "v3-versioned-pair-events")]
#[test]
fn versioned_rescheduling_repairs_raw_stored_microbiome_state() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    insert_route_test_microbiome(&mut shard, &program, 0, escherichia_coli, bla_z_bit);

    shard.reschedule_versioned_microbiome_pair(0, escherichia_coli, 30_000, 42);

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        0,
        "the versioned reschedule boundary must repair the stored state"
    );
}

#[test]
fn fused_initializer_repairs_stored_state_and_sanitizes_caller_mask() {
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, _bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m_bit = 1u64 << route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );

    shard.initialize_new_microbiome_resistance(
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        30_000,
        42,
        None,
    );

    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "the fused initializer must repair stored state and sanitize the caller mask"
    );
}

#[test]
fn equal_compartment_masks_repair_both_stored_states() {
    // Port of the independent probe: BOTH compartments start at
    // eligible | transferable-host-ineligible (sanitized-equal); both
    // stored states and the auxiliaries must be repaired.
    let people = 4usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    enable_production_donor_index(&mut shard, people, &program);
    // Seed donor presence production-style from the raw initial masks.
    {
        let index = shard.hgt_donor_index.as_mut().expect("index");
        index.transition_microbiome(0, escherichia_coli, 0, bla_z_bit | ctx_m_bit, false);
        index.transition_infection(
            0,
            escherichia_coli,
            0,
            bla_z_bit | ctx_m_bit,
            bla_z_bit | ctx_m_bit,
        );
    }

    shard.apply_activity(30_000, 0);

    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record], ctx_m_bit,
        "infection any must be repaired under sanitized-equal masks"
    );
    assert_eq!(
        shard.infections[escherichia_coli].majority_mask[record], ctx_m_bit,
        "infection majority must be repaired and stay a subset of any"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit,
        "microbiome stored mask must be repaired under sanitized-equal masks"
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0
    );
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + ctx_m],
        1
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(!index.has_mechanism(0, escherichia_coli, bla_z));
    assert!(index.has_mechanism(0, escherichia_coli, ctx_m));
}

#[test]
fn compartment_draw_miss_repairs_both_stored_states() {
    let people = 4usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let host_mask = program.host_eligible_mechanism_mask(escherichia_coli);
    let second_eligible_bit = (0..program.mechanism_count())
        .map(|mechanism| 1u64 << mechanism)
        .find(|&bit| host_mask & bit != 0 && bit != ctx_m_bit)
        .expect("fixture needs a second E. coli-eligible mechanism");

    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | second_eligible_bit,
    );
    enable_production_donor_index(&mut shard, people, &program);
    {
        let index = shard.hgt_donor_index.as_mut().expect("index");
        index.transition_microbiome(
            0,
            escherichia_coli,
            0,
            bla_z_bit | second_eligible_bit,
            false,
        );
        index.transition_infection(
            0,
            escherichia_coli,
            0,
            bla_z_bit | ctx_m_bit,
            bla_z_bit | second_eligible_bit,
        );
    }

    // Sanitized compartments differ (CTX-M vs second eligible), so the
    // transfer draw is evaluated; pick a verified miss seed.
    let transfer_probability = shard
        .resistance_program
        .compartment_transfer_probability()
        .clamp(0.0, 1.0);
    assert!(transfer_probability > 0.0);
    let timestep = 30_000u64;
    let global_start = shard.global_start;
    let draw_for = |seed: u64| {
        unit_f64(splitmix64(
            seed ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                ^ (global_start as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                ^ (escherichia_coli as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ 0x243F_6A88_85A3_08D3,
        ))
    };
    let miss_seed = (0u64..10_000)
        .find(|&candidate| draw_for(candidate) >= transfer_probability)
        .expect("fixture could not find a transfer-missing seed");

    shard.apply_activity(timestep, miss_seed);

    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record], ctx_m_bit,
        "infection any must be repaired on a draw miss"
    );
    assert_eq!(
        shard.infections[escherichia_coli].majority_mask[record], ctx_m_bit,
        "infection majority must be repaired on a draw miss"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        second_eligible_bit,
        "microbiome must be repaired on a draw miss, gaining nothing"
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(!index.has_mechanism(0, escherichia_coli, bla_z));
    assert!(
        index.has_mechanism(0, escherichia_coli, ctx_m),
        "eligible donor presence must survive the repair"
    );
}

#[test]
fn compartment_no_op_union_repairs_both_stored_states() {
    let people = 4usize;
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    let host_mask = program.host_eligible_mechanism_mask(escherichia_coli);
    let second_eligible_bit = (0..program.mechanism_count())
        .map(|mechanism| 1u64 << mechanism)
        .find(|&bit| host_mask & bit != 0 && bit != ctx_m_bit)
        .expect("fixture needs a second E. coli-eligible mechanism");

    // Sanitized infection (CTX-M + second) strictly contains sanitized
    // microbiome (CTX-M): the union adds nothing to the infection even
    // when the draw succeeds.
    let record = push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit | second_eligible_bit,
        0,
    );
    insert_route_test_microbiome(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
    );
    enable_production_donor_index(&mut shard, people, &program);
    {
        let index = shard.hgt_donor_index.as_mut().expect("index");
        index.transition_microbiome(0, escherichia_coli, 0, bla_z_bit | ctx_m_bit, false);
        index.transition_infection(
            0,
            escherichia_coli,
            0,
            bla_z_bit | ctx_m_bit | second_eligible_bit,
            bla_z_bit | ctx_m_bit,
        );
    }

    let transfer_probability = shard
        .resistance_program
        .compartment_transfer_probability()
        .clamp(0.0, 1.0);
    let timestep = 30_000u64;
    let global_start = shard.global_start;
    let hit_seed = (0u64..2_000_000)
        .find(|&candidate| {
            unit_f64(splitmix64(
                candidate
                    ^ timestep.wrapping_mul(0xD1B5_4A32_D192_ED03)
                    ^ (global_start as u64).wrapping_mul(0x94D0_49BB_1331_11EB)
                    ^ (escherichia_coli as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ 0x243F_6A88_85A3_08D3,
            )) < transfer_probability
        })
        .expect("fixture could not find a transfer-triggering seed");

    shard.apply_activity(timestep, hit_seed);

    assert_eq!(
        shard.infections[escherichia_coli].any_mask[record],
        ctx_m_bit | second_eligible_bit,
        "infection must be repaired and gain nothing from the no-op union"
    );
    assert_eq!(
        shard.infections[escherichia_coli].majority_mask[record],
        ctx_m_bit | second_eligible_bit,
        "majority must be repaired alongside any"
    );
    assert_eq!(
        shard.microbiomes.mask(0, escherichia_coli),
        ctx_m_bit | second_eligible_bit,
        "microbiome must be repaired and gain only eligible union bits"
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(!index.has_mechanism(0, escherichia_coli, bla_z));
    assert!(
        index.has_mechanism(0, escherichia_coli, ctx_m),
        "eligible donor presence must survive the no-op union repair"
    );
}

#[test]
fn pre_rule_publication_never_observes_host_ineligible_state() {
    // Seed raw invalid INITIAL state (tracker activated from the raw mask,
    // mirroring a corrupt construction), then run the same construction
    // repair GenotypeShard::new runs, then the real pre-rule capture.
    let people = 4usize;
    let (mut shard, program) = route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    let (escherichia_coli, bla_z, bla_z_bit) = route_test_transferable_host_gap(&program);
    let ctx_m = route_test_mechanism_idx(ResistanceMechanism::EnzymeEsblCtxM);
    let ctx_m_bit = 1u64 << ctx_m;
    push_route_test_infection(
        &mut shard,
        &program,
        0,
        escherichia_coli,
        bla_z_bit | ctx_m_bit,
        0,
    );
    let tracker_base = escherichia_coli * program.mechanism_count();
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        1,
        "fixture must start with the invalid bit inside the tracker"
    );

    shard.repair_initial_stored_state();
    shard.capture_pre_rule_calibration_snapshot();

    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + bla_z],
        0,
        "construction repair must remove the invalid bit from the tracker"
    );
    assert_eq!(
        shard.infection_mechanism_tracker.counts[tracker_base + ctx_m],
        1,
        "construction repair must retain the eligible bit"
    );
    assert_eq!(
        shard.pre_rule_mechanism_counts[tracker_base + bla_z],
        0,
        "the pre-rule prevalence observer must never see the invalid bit"
    );
    assert_eq!(shard.pre_rule_mechanism_counts[tracker_base + ctx_m], 1);
}

#[test]
fn pending_hgt_transition_keeps_added_bits_out_of_the_old_mask() {
    let mut state = HgtBacteriaState::new(0);
    state.microbiome_mask = 1 << 1;
    state.infection_mask = 1 << 2;
    state.added_mask = 1 << 3;
    let old_mask = state.stored_mask();
    let new_mask = state.combined_mask();
    assert_eq!(old_mask, (1 << 1) | (1 << 2));
    assert_eq!(new_mask, old_mask | (1 << 3));

    let mut index = HgtDonorIndex::new(1, 1, 8, [(0, 3)]);
    index.transition_microbiome(0, 0, old_mask, new_mask, false);
    assert!(index.has_mechanism(0, 0, 3));
}

#[test]
fn native_carrier_reconciliation_matches_scalar_flags_and_deltas() {
    if !native_carrier_reconciliation_available() {
        return;
    }

    const PEOPLE: usize = 1_024;
    let bacteria_masks = (0..PEOPLE)
        .map(|person| splitmix64(person as u64 ^ 0xA17E_5EED_D15E_A5E5))
        .collect::<Vec<_>>();
    for &bacteria in &[0usize, 1, 17, 41] {
        let bacteria_bit = 1u64 << bacteria;
        for &len in &[0usize, 1, 7, 8, 9, 31, 257] {
            let persons = (0..len)
                .map(|record| {
                    (splitmix64(
                        record as u64 ^ (bacteria as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15),
                    ) as usize
                        % PEOPLE) as u32
                })
                .collect::<Vec<_>>();
            let mut flags = (0..len)
                .map(|record| {
                    splitmix64(
                        record as u64 ^ (bacteria as u64).wrapping_mul(0xD1B5_4A32_D192_ED03),
                    ) as u8
                })
                .collect::<Vec<_>>();
            let levels = (0..len)
                .map(|record| {
                    // Cover levels below, at and above INFECTION_EPS so the
                    // test detects a change to the strict `13e99a3` predicate.
                    const CHOICES: [f64; 5] = [0.0, 0.0005, INFECTION_EPS, 0.0015, 0.5];
                    CHOICES[(splitmix64(
                        record as u64 ^ (bacteria as u64).wrapping_mul(0x27D4_EB2F_1656_67C5),
                    ) % 5) as usize]
                })
                .collect::<Vec<_>>();
            let mut expected_flags = flags.clone();
            let mut expected_deltas = [0i64; 2];
            for (record, &person) in persons.iter().enumerate() {
                let carrier = bacteria_masks[person as usize] & bacteria_bit != 0;
                let was_carrier = expected_flags[record] & INFECTION_CARRIER != 0;
                if carrier == was_carrier {
                    continue;
                }
                let delta = if carrier { 1 } else { -1 };
                // The flag flips for every record; only above-epsilon
                // records move the context stocks.
                if levels[record] > INFECTION_EPS {
                    expected_deltas[0] += delta;
                    if expected_flags[record] & INFECTION_ANY_RESISTANCE != 0 {
                        expected_deltas[1] += delta;
                    }
                }
                if carrier {
                    expected_flags[record] |= INFECTION_CARRIER;
                } else {
                    expected_flags[record] &= !INFECTION_CARRIER;
                }
            }

            let deltas = native_reconcile_infection_carriage(
                &persons,
                &mut flags,
                &levels,
                &bacteria_masks,
                bacteria_bit,
            );
            assert_eq!(flags, expected_flags);
            assert_eq!(deltas, expected_deltas);
        }
    }
}

#[test]
fn donor_ordinal_geometric_sampling_has_bernoulli_moments_without_rank_bias() {
    let people = 8_192usize;
    let mechanism = 3usize;
    let bit = 1u64 << mechanism;
    let donor_people: Vec<u32> = (0..people)
        .filter(|person| person % 7 == 1 || person % 31 == 0)
        .map(|person| person as u32)
        .collect();
    let mut index = HgtDonorIndex::new(people, 1, 8, [(0, mechanism)]);
    for &person in &donor_people {
        index.transition_microbiome(person as usize, 0, 0, bit, false);
    }

    let probability = 0.025f64;
    let inverse_log_failure = 1.0 / (-probability).ln_1p();
    let samples = 20_000usize;
    let probes = [0, donor_people.len() / 2, donor_people.len() - 1];
    let mut probe_hits = [0usize; 3];
    let mut total_hits = 0usize;
    for sample in 0..samples {
        let mut stream = splitmix64(
            0xA54F_F53A_5F1D_36F1u64 ^ (sample as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15),
        );
        let mut ordinal = hgt_geometric_failures_log(stream, probability, inverse_log_failure);
        while ordinal < donor_people.len() {
            assert_eq!(
                index.select(0, mechanism, ordinal),
                Some(donor_people[ordinal])
            );
            total_hits += 1;
            for (probe, hits) in probes.iter().zip(&mut probe_hits) {
                *hits += usize::from(ordinal == *probe);
            }
            stream = splitmix64(stream);
            ordinal = ordinal
                .saturating_add(1)
                .saturating_add(hgt_geometric_failures_log(
                    stream,
                    probability,
                    inverse_log_failure,
                ));
        }
    }

    let expected_total = samples as f64 * donor_people.len() as f64 * probability;
    let total_standard_deviation = (expected_total * (1.0 - probability)).sqrt();
    assert!(
        (total_hits as f64 - expected_total).abs() <= 8.0 * total_standard_deviation,
        "donor frontier total {total_hits} differs from expected {expected_total}"
    );
    let expected_probe = samples as f64 * probability;
    let probe_standard_deviation = (expected_probe * (1.0 - probability)).sqrt();
    for (probe, hits) in probes.into_iter().zip(probe_hits) {
        assert!(
            (hits as f64 - expected_probe).abs() <= 8.0 * probe_standard_deviation,
            "donor ordinal {probe} count {hits} differs from expected {expected_probe}"
        );
    }
}
