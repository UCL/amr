use super::*;

// ------------------------------------------------------------------
// Check pre-transfer donor membership against official correction
// `908338e9e467e59a07b7699c0ffddf337cdef900` at tip `13e99a3`.
// The transition-maintained index supplies membership. Buffering
// HGT-created raises freezes it for the phase. Each candidate still
// has to satisfy the official donor predicate.
// Only the stochastic geometric inclusion decisions are fixed. Each
// selector maps positions to people itself, so both frontier and dense
// candidate construction remain under test.
// ------------------------------------------------------------------

fn hgt_one_person_shard() -> (GenotypeShard, Arc<V3ScientificProgram>) {
    hgt_shard_with_people(1, true)
}

/// Builds one single-worker shard. `reset` clears every person-scoped
/// plane so causal fixtures are exact; the structural probe passes
/// `false` to keep the constructor-seeded SyntheticStress population.
fn hgt_shard_with_people(people: usize, reset: bool) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let worker_count = 1usize;
    // These witnesses require nonempty paths and both correction streams.
    let programs = CompiledScientificPrograms::from_store(
        crate::config::reference_inputs_for_test(),
        people,
        0.5,
        64,
    );
    let program = Arc::clone(&programs.program);
    let bacteria_count = program.bacteria_count();
    let drug_count = program.drug_count();
    let program_ref = &program;
    let applicable_mechanism_mask_by_pair = (0..bacteria_count)
        .flat_map(|bacteria| {
            (0..drug_count).map(move |drug| {
                (0..program_ref.mechanism_count()).fold(0u64, |mask, mechanism| {
                    mask | (u64::from(program_ref.mechanism_applies(mechanism, bacteria, drug))
                        << mechanism)
                })
            })
        })
        .collect::<Vec<_>>();
    let profile_exchange = Arc::new(ProfileReservoirExchange::new_with_resistance_masks(
        worker_count,
        programs
            .acquisition
            .hospital_resistance_prune_susceptible_percent()
            .to_vec(),
        applicable_mechanism_mask_by_pair,
        crate::engine_v3::profile_reservoir::LocalPersistenceParams::DISABLED,
    ));
    let summary_exchange = Arc::new(SummaryExchange::new(
        worker_count,
        bacteria_count,
        drug_count,
        program.mechanism_count(),
        false,
        true,
        true,
        true,
        true,
        true,
    ));
    let daily_summary_exchange = Arc::new(DailySummaryExchange::new(
        worker_count,
        DailySummaryLayout::new(bacteria_count),
        true,
        true,
        false,
        true,
        false,
        false,
        drug_count,
        false,
        false,
    ));
    let config = GenotypeEpochRuntimeConfig {
        people,
        worker_count,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: false,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    };
    let mut shard = GenotypeShard::new(
        0,
        0,
        people,
        CpuAffinity::unpinned(),
        &config,
        Arc::clone(&programs.program),
        Arc::clone(&programs.acquisition),
        Arc::clone(&programs.acquisition_envelopes),
        profile_exchange,
        Arc::clone(&programs.syndrome),
        Arc::clone(&programs.clinical),
        Arc::clone(&programs.testing),
        Arc::clone(&programs.care),
        Arc::clone(&programs.treatment),
        Arc::clone(&programs.resistance),
        Arc::clone(&programs.mortality),
        Arc::clone(&programs.lifecycle),
        Arc::clone(&programs.demography),
        Arc::clone(&summary_exchange),
        Arc::clone(&daily_summary_exchange),
        Arc::new(RegionalResistanceExchange::new(
            worker_count,
            programs.program.bacteria_count(),
            programs.program.drug_count(),
        )),
        #[cfg(feature = "v3-b17-mode-observer")]
        Arc::new(B17ModeObserverExchange::new()),
        Arc::new(EpochBarrier::new(worker_count)),
        Arc::new(PipelinedEpochExchange::new(worker_count)),
        None,
    );
    summary_exchange.prepare_log(1);
    daily_summary_exchange.prepare_log(1);
    if reset {
        // Reset every person-scoped plane so the fixture is exact.
        for infection in shard.infections.iter_mut() {
            *infection = InfectionSlab::default();
        }
        shard.person_infections = PersonInfectionIndex::new(people);
        shard.active_infections_by_person = vec![0; people];
        shard.active_clinical_infections_by_person = vec![0; people];
        shard.treatments = TreatmentExposureStore::new(people);
        shard.microbiomes =
            DenseMicrobiomeStore::new(people, bacteria_count, program.mechanism_count());
    }
    (shard, program)
}

/// Pushes one fixture infection (level 1.0, above INFECTION_EPS, with
/// any and majority set to `mask`) and links every side plane.
fn hgt_push_infection(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    mask: u64,
    syndrome: u8,
) -> usize {
    let profile = shard
        .infection_genotypes
        .activate_mask(program, bacteria, mask);
    let record = shard.infections[bacteria].push(
        person as u32,
        0x5EED,
        mask,
        mask,
        profile,
        syndrome,
        1.0,
        0.0,
        1.0,
        0,
        -30.0,
        0,
        false,
        mask != 0,
        false,
    );
    shard.infection_mechanism_tracker.activate(bacteria, mask);
    let link = shard.person_infections.insert(person, bacteria, record);
    shard.infections[bacteria].person_link[record] = link;
    shard.active_infections_by_person[person] += 1;
    shard.active_above_eps_infections_by_person[person] += 1;
    if program.included_in_clinical_population_summary(bacteria) {
        increment_person_count(
            &mut shard.active_clinical_infections_by_person[person],
            &mut shard.clinically_infected_people,
        );
    }
    // The fixture inserts a record at level 1.0, above epsilon. Update
    // the tracker as the production hook does. Untracked fixtures skip
    // the exchange write. Tracked fixtures seed through
    // `seed_infection_context_stocks` instead.
    current_state::infection_activated(
        &shard.daily_summary_exchange,
        &mut shard.current_state,
        shard.worker_id,
        person,
        bacteria,
        usize::from(syndrome),
        program.included_in_clinical_population_summary(bacteria),
        shard
            .infection_genotypes
            .profile_has_any_stored_positive(bacteria, profile),
        shard.treatments.current_mask(person),
        program.drug_count(),
    );
    record
}

/// The chain fixture: target mechanism M hops A -> B -> C; B already
/// carries the unrelated transferable mechanism X, so B belongs to the
/// pre-phase donor population independent of M.
struct HgtChain {
    mechanism: usize,
    x_mechanism: usize,
    a: usize,
    b: usize,
    c: usize,
    path_ab: u32,
    path_bc: u32,
}

/// Picks (M, X, A, B, C) with distinct bacteria such that both M hops
/// exist with positive baseline and (a,b,M) precedes (b,c,M) in path
/// order (so the mutation leg's freshened read observes the committed
/// A -> B transfer), no positive-baseline (a,c,M) bypass exists, X is a
/// different mechanism with a positive-baseline B-donor path, both hops
/// share a compartment and satisfy host/receipt eligibility, and the
/// accept ratios a bounded seed search can force are positive.
fn pick_hgt_chain(shard: &GenotypeShard) -> HgtChain {
    let program = &shard.program;
    let paths = shard.resistance_program.hgt_envelope_paths();
    let path_index = |donor: usize, recipient: usize, mechanism: usize| {
        paths.iter().position(|path| {
            path.donor_bacteria as usize == donor
                && path.recipient_bacteria as usize == recipient
                && path.mechanism as usize == mechanism
        })
    };
    let ratio = |donor: usize,
                 recipient: usize,
                 majority: bool,
                 donor_inf: bool,
                 recipient_inf: bool,
                 baseline: f64| {
        let shared = shard
            .resistance_program
            .presence_compartment_mask(donor, true, None)
            & shard
                .resistance_program
                .presence_compartment_mask(recipient, true, None);
        if shared == 0 || baseline <= 0.0 {
            return 0.0;
        }
        let actual = shard.resistance_program.hgt_mechanism_probability(
            donor,
            recipient,
            majority,
            false,
            false,
            donor_inf,
            recipient_inf,
            shared,
        );
        actual / baseline
    };
    let mut seconds_by_donor: std::collections::BTreeMap<usize, Vec<usize>> =
        std::collections::BTreeMap::new();
    let mut mechanisms_by_donor: std::collections::BTreeMap<
        usize,
        std::collections::BTreeSet<usize>,
    > = std::collections::BTreeMap::new();
    for (idx, path) in paths.iter().enumerate() {
        if path.baseline_probability > 0.0 {
            let donor = path.donor_bacteria as usize;
            seconds_by_donor.entry(donor).or_default().push(idx);
            mechanisms_by_donor
                .entry(donor)
                .or_default()
                .insert(path.mechanism as usize);
        }
    }
    let mut best: Option<(f64, HgtChain)> = None;
    for first in paths {
        let mechanism = first.mechanism as usize;
        let a = first.donor_bacteria as usize;
        let b = first.recipient_bacteria as usize;
        if first.baseline_probability <= 0.0 {
            continue;
        }
        for &second_idx in seconds_by_donor.get(&b).into_iter().flatten() {
            let second = &paths[second_idx];
            if second.mechanism as usize != mechanism {
                continue;
            }
            let c = second.recipient_bacteria as usize;
            if c == a || c == b {
                continue;
            }
            let path_ab = path_index(a, b, mechanism).expect("first hop") as u32;
            let path_bc = path_index(b, c, mechanism).expect("second hop") as u32;
            if path_ab >= path_bc {
                continue;
            }
            // A direct (a,c,M) path is allowed: its natural candidate
            // is forced to miss by the seed search's miss constraints,
            // which cover every baseline-positive A-donor M path whose
            // recipient is not b.
            let bit = 1u64 << mechanism;
            if program.host_eligible_mechanism_mask(a) & bit == 0
                || program.host_eligible_mechanism_mask(b) & bit == 0
                || program.host_eligible_mechanism_mask(c) & bit == 0
                || !program.mechanism_allows_hgt_receipt(mechanism, b)
                || !program.mechanism_allows_hgt_receipt(mechanism, c)
            {
                continue;
            }
            let r1 = ratio(a, b, true, true, true, first.baseline_probability);
            let r2 = ratio(b, c, false, true, false, second.baseline_probability);
            if r1 < 0.05 || r2 < 0.02 {
                continue;
            }
            let Some(&x_mechanism) = mechanisms_by_donor.get(&b).and_then(|mechanisms| {
                mechanisms.iter().find(|&&candidate| candidate != mechanism)
            }) else {
                continue;
            };
            let score = r1 * r2 * r2;
            let chain = HgtChain {
                mechanism,
                x_mechanism,
                a,
                b,
                c,
                path_ab,
                path_bc,
            };
            if best
                .as_ref()
                .is_none_or(|(best_score, _)| score > *best_score)
            {
                best = Some((score, chain));
            }
        }
    }
    best.expect("fixture requires a transferable three-bacterium chain with an X donor")
        .1
}

/// Recomputes one hop's accept decision for a candidate seed at the
/// fixture context (community, no antibiotic pressure): pure, bounded,
/// and exactly the production draw identity.
#[allow(clippy::too_many_arguments)]
fn hgt_accept_passes(
    shard: &GenotypeShard,
    timestep: u64,
    seed: u64,
    donor: usize,
    recipient: usize,
    mechanism: usize,
    majority: bool,
    donor_inf: bool,
    recipient_inf: bool,
) -> bool {
    let path = shard
        .resistance_program
        .hgt_envelope_paths()
        .iter()
        .find(|path| {
            path.donor_bacteria as usize == donor
                && path.recipient_bacteria as usize == recipient
                && path.mechanism as usize == mechanism
        })
        .expect("hop path");
    let path_seed = seed
        ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
        ^ (shard.global_start as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
        ^ (donor as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
        ^ (recipient as u64).wrapping_mul(0xD6E8_FD93_3C8D_4F13)
        ^ (mechanism as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
    let shared = shard
        .resistance_program
        .presence_compartment_mask(donor, true, None)
        & shard
            .resistance_program
            .presence_compartment_mask(recipient, true, None);
    let actual = shard.resistance_program.hgt_mechanism_probability(
        donor,
        recipient,
        majority,
        false,
        false,
        donor_inf,
        recipient_inf,
        shared,
    );
    let accept_draw = splitmix64(
        path_seed
            ^ ((shard.global_start + 0) as u64).wrapping_mul(0xBBE0_5633_03A4_61A5)
            ^ 0xDB4F_0B91_75AE_2165,
    );
    actual > 0.0 && unit_f64(accept_draw) < (actual / path.baseline_probability).clamp(0.0, 1.0)
}

/// Recomputes whether one path's baseline geometric draw misses the
/// only fixture position (count = 1 in both routes' domains): pure and
/// exactly the production gather's first-jump law.
fn hgt_baseline_misses(shard: &GenotypeShard, timestep: u64, seed: u64, path_idx: usize) -> bool {
    let path = shard.resistance_program.hgt_envelope_paths()[path_idx];
    if path.baseline_probability <= 0.0 {
        return true;
    }
    let path_seed = seed
        ^ timestep.wrapping_mul(0xA24B_AED4_963E_E407)
        ^ (shard.global_start as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
        ^ (path.donor_bacteria as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
        ^ (path.recipient_bacteria as u64).wrapping_mul(0xD6E8_FD93_3C8D_4F13)
        ^ (path.mechanism as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
    let stream = splitmix64(path_seed ^ 0x243F_6A88_85A3_08D3);
    hgt_geometric_failures(
        hgt_compiled_geometric_enabled(),
        &shard.resistance_program,
        path.baseline_geometric_table,
        stream,
        path.baseline_probability,
        path.baseline_inverse_log_failure,
        1,
    ) >= 1
}

/// Bounded pure seed search: hop 1 and hop 2 accepts pass on the needed
/// days in the given `(majority, donor_infection, recipient_infection)`
/// contexts, and every baseline-positive path whose natural candidate
/// could perturb exact evaluation/transfer counts misses the fixture
/// position on both days. No runtime is constructed per candidate.
fn find_hgt_chain_seed(
    shard: &GenotypeShard,
    chain: &HgtChain,
    timestep: u64,
    hop1_ctx: (bool, bool, bool),
    hop2_ctx: (bool, bool, bool),
) -> u64 {
    let paths = shard.resistance_program.hgt_envelope_paths();
    let constrained: Vec<usize> = paths
        .iter()
        .enumerate()
        .filter(|(_, path)| path.baseline_probability > 0.0)
        .filter(|(_, path)| {
            let donor = path.donor_bacteria as usize;
            let recipient = path.recipient_bacteria as usize;
            let mechanism = path.mechanism as usize;
            (donor == chain.a && mechanism == chain.mechanism && recipient != chain.b)
                || (donor == chain.b && mechanism == chain.x_mechanism)
                || (donor == chain.b && mechanism == chain.mechanism && recipient != chain.c)
        })
        .map(|(idx, _)| idx)
        .collect();
    (0u64..65_536)
        .find(|&seed| {
            hgt_accept_passes(
                shard,
                timestep,
                seed,
                chain.a,
                chain.b,
                chain.mechanism,
                hop1_ctx.0,
                hop1_ctx.1,
                hop1_ctx.2,
            ) && hgt_accept_passes(
                shard,
                timestep,
                seed,
                chain.b,
                chain.c,
                chain.mechanism,
                hop2_ctx.0,
                hop2_ctx.1,
                hop2_ctx.2,
            ) && hgt_accept_passes(
                shard,
                timestep + 1,
                seed,
                chain.b,
                chain.c,
                chain.mechanism,
                hop2_ctx.0,
                hop2_ctx.1,
                hop2_ctx.2,
            ) && constrained.iter().all(|&idx| {
                hgt_baseline_misses(shard, timestep, seed, idx)
                    && hgt_baseline_misses(shard, timestep + 1, seed, idx)
            })
        })
        .expect("a forcing seed must exist within the bounded search")
}

/// Builds the chain fixture: A an infection-only majority M donor, B an
/// above-EPS infection carrying the unrelated transferable X plus an
/// empty carriage, C carriage only. Returns the built shard, chain,
/// target bit, timestep, and searched seed, with the forced positions
/// for both hops installed.
fn hgt_chain_fixture(freshen: bool) -> (GenotypeShard, HgtChain, u64, u64, u64) {
    let (mut shard, program) = hgt_one_person_shard();
    let chain = pick_hgt_chain(&shard);
    let m_bit = 1u64 << chain.mechanism;
    let x_bit = 1u64 << chain.x_mechanism;
    hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
    hgt_push_infection(&mut shard, &program, 0, chain.b, x_bit, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, chain.b, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, chain.c, 0);
    reseed_hgt_index(&mut shard);
    shard.treatments.rebuild_activity_snapshot();
    assert!(
        !shard.care_population.is_hospitalized(0),
        "fixture requires the community (non-hospitalized) envelope context"
    );
    shard.hgt_live_donor_lookup_for_test = freshen;
    let timestep = 26_000u64;
    let seed = find_hgt_chain_seed(
        &shard,
        &chain,
        timestep,
        (true, true, true),
        (false, true, false),
    );
    shard.hgt_forced_candidate_positions_for_test = vec![(chain.path_ab, 0), (chain.path_bc, 0)];
    (shard, chain, m_bit, timestep, seed)
}

// Follow the three-bacterium chain through production application
// and commit. On day D only A donates M. After A -> B, B remains a
// pre-phase donor for unrelated X but cannot donate M until the index
// flush. The second hop occurs at D+1. A control that consults live
// post-transfer membership exposes same-day receipt by C.
// Both selector processes run this test. On day D the frontier has
// an empty (b,M) plane and produces no B -> C candidate. The dense
// selector enumerates that candidate and the frozen predicate rejects it.
#[test]
fn hgt_pre_transfer_snapshot_blocks_same_phase_retransmission() {
    let frontier_process = hgt_donor_frontier_enabled();
    // Mutation leg (paired oracle): must show C receiving M during D or
    // the freshening seam is vacuous.
    let (mut mutant, chain, m_bit, timestep, seed) = hgt_chain_fixture(true);
    let (_evaluations_m, transfers_m, _rejections_m, _checksum_m) =
        mutant.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers_m, 2,
        "the freshened live donor lookup must allow A -> B and B -> C during D"
    );
    assert!(
        mutant.microbiomes.mask(0, chain.c) & m_bit != 0,
        "mutation witness: a live donor lookup commits B -> C on day D"
    );

    // Law leg.
    let (mut shard, chain, m_bit, timestep, seed) = hgt_chain_fixture(false);
    shard.assert_hgt_donor_index_matches_state();
    let (evaluations_d, transfers_d, rejections_d, _checksum_d) =
        shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers_d, 1,
        "exactly the A -> B transfer commits during D"
    );
    assert!(
        shard.microbiomes.mask(0, chain.b) & m_bit != 0,
        "B's carriage received M during D"
    );
    assert!(
        shard.infections[chain.b]
            .any_mask
            .iter()
            .any(|mask| mask & m_bit != 0),
        "B's above-EPS infection received M during D (dual-compartment publication)"
    );
    assert_eq!(
        shard.microbiomes.mask(0, chain.c) & m_bit,
        0,
        "the pre-phase law rejects B as an M donor during D"
    );
    if frontier_process {
        assert_eq!(
            evaluations_d, 1,
            "frontier route: the empty (b,M) plane yields no B -> C candidate at D"
        );
        assert_eq!(rejections_d, 0);
    } else {
        assert!(
            evaluations_d >= 2,
            "dense route: both forced candidates are enumerated"
        );
        assert!(
            rejections_d >= 1,
            "dense route: the frozen predicate rejected the B -> C candidate during D"
        );
    }
    shard.assert_hgt_donor_index_matches_state();
    let index = shard.hgt_donor_index.as_ref().expect("index");
    assert!(
        index.has_mechanism(0, chain.b, chain.mechanism),
        "the phase-end flush made B donor-eligible for D+1"
    );
    assert!(!index.has_mechanism(0, chain.c, chain.mechanism));
    let (evaluations_d1, transfers_d1, _rejections_d1, _checksum_d1) =
        shard.progress_hgt_uniform(timestep + 1, seed);
    assert_eq!(transfers_d1, 1, "the second hop occurs on day D+1");
    assert!(
        shard.microbiomes.mask(0, chain.c) & m_bit != 0,
        "C receives M on day D+1"
    );
    if frontier_process {
        assert_eq!(
            evaluations_d1, 2,
            "frontier route at D+1: both forced positions now resolve"
        );
    }
    shard.assert_hgt_donor_index_matches_state();
}

// Contract B: the exact predicate's contents match the official
// snapshot — infection-only, carriage-only, dual-compartment,
// strict below-EPS exclusion, majority versus minority context.
#[test]
fn hgt_donor_predicate_matches_official_snapshot_contents() {
    let (mut shard, program) = hgt_one_person_shard();
    let chain = pick_hgt_chain(&shard);
    let (mechanism, a) = (chain.mechanism, chain.a);
    let bit = 1u64 << mechanism;
    let record = hgt_push_infection(&mut shard, &program, 0, a, bit, 0);
    reseed_hgt_index(&mut shard);
    let plane = shard
        .hgt_donor_index
        .as_ref()
        .and_then(|index| index.plane_of(a, mechanism));
    assert!(
        shard.hgt_donor_at_phase_start(0, plane, a, mechanism, bit),
        "an above-EPS infection carrying M is a donor"
    );
    let donor = shard.hgt_bacteria_state(0, a).expect("state");
    assert!(donor.has_infection() && donor.infection_above_eps);
    assert_ne!(
        donor.majority_mask & donor.infection_mask & bit,
        0,
        "majority & any above EPS donates at 1.0"
    );
    // Minority: mechanism in any but not majority.
    shard.infections[a].majority_mask[record] = 0;
    let donor = shard.hgt_bacteria_state(0, a).expect("state");
    assert_eq!(
        donor.majority_mask & donor.infection_mask & bit,
        0,
        "mechanism only in any donates at the minority multiplier"
    );
    assert!(
        shard.hgt_donor_at_phase_start(0, plane, a, mechanism, bit),
        "a minority infection donor is still a donor"
    );
    // Strict below-EPS infection-only exclusion.
    shard.infections[a].level[record] = INFECTION_EPS * 0.5;
    assert!(
        !shard.hgt_donor_at_phase_start(0, plane, a, mechanism, bit),
        "below-EPS infection-only state is never a donor"
    );
    // Carriage carrying the mechanism: donor even with a sub-EPS
    // infection; the sub-EPS infection contributes no infection context.
    insert_route_test_microbiome(&mut shard, &program, 0, a, bit);
    assert!(
        shard.hgt_donor_at_phase_start(0, plane, a, mechanism, bit),
        "carriage carrying M is a donor"
    );
    let donor = shard.hgt_bacteria_state(0, a).expect("state");
    assert!(
        !(donor.has_infection() && donor.infection_above_eps),
        "a sub-EPS infection contributes no infection context"
    );
    // Union membership is required: a mechanism the person lacks
    // everywhere is rejected even though an indexed plane exists.
    let x_plane = shard
        .hgt_donor_index
        .as_ref()
        .and_then(|index| index.plane_of(a, chain.x_mechanism));
    assert!(
        !shard.hgt_donor_at_phase_start(
            0,
            x_plane,
            a,
            chain.x_mechanism,
            1u64 << chain.x_mechanism
        ),
        "a non-member is never a donor"
    );
}

// Contract B (multiplier stability): a donor's majority/minority
// context is phase-invariant across commits — HGT never writes majority
// masks and a carried mechanism cannot be re-received.
#[test]
fn hgt_donor_context_is_phase_invariant_across_commits() {
    let (mut shard, chain, m_bit, timestep, seed) = hgt_chain_fixture(false);
    let context = |shard: &GenotypeShard, bacteria: usize| {
        let donor = shard.hgt_bacteria_state(0, bacteria).expect("state");
        (
            donor.has_infection() && donor.infection_above_eps,
            (donor.majority_mask & donor.infection_mask & m_bit) != 0,
        )
    };
    let before = context(&shard, chain.a);
    let (_evaluations, transfers, _rejections, _checksum) =
        shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(transfers, 1);
    assert_eq!(
        context(&shard, chain.a),
        before,
        "the donor's majority/minority context cannot change mid-phase"
    );
    let b_donor = shard.hgt_bacteria_state(0, chain.b).expect("state");
    assert!(b_donor.has_infection() && b_donor.infection_above_eps);
    assert_eq!(
        b_donor.majority_mask & b_donor.infection_mask & m_bit,
        0,
        "a mechanism received into any stays minority"
    );
}

// Contract B (duplicate suppression): two donors of M for one recipient
// produce exactly one accepted transfer through natural candidacy; the
// live recipient check suppresses the second donor.
#[test]
fn hgt_duplicate_transfer_is_suppressed_with_single_accepted_count() {
    let (mut shard, program) = hgt_one_person_shard();
    let paths = shard.resistance_program.hgt_envelope_paths();
    let mut donors_by_pair: std::collections::BTreeMap<(usize, usize), Vec<(usize, u32)>> =
        std::collections::BTreeMap::new();
    for (idx, path) in paths.iter().enumerate() {
        if path.baseline_probability > 0.0 {
            donors_by_pair
                .entry((path.recipient_bacteria as usize, path.mechanism as usize))
                .or_default()
                .push((path.donor_bacteria as usize, idx as u32));
        }
    }
    let (mechanism, a, b, c, path_ac, path_bc) = donors_by_pair
        .iter()
        .filter(|(_, donors)| donors.len() >= 2)
        .find_map(|(&(c, mechanism), donors)| {
            let a = donors[0].0;
            let b = donors[1].0;
            let bit = 1u64 << mechanism;
            let eligible = program.host_eligible_mechanism_mask(a) & bit != 0
                && program.host_eligible_mechanism_mask(b) & bit != 0
                && program.host_eligible_mechanism_mask(c) & bit != 0
                && program.mechanism_allows_hgt_receipt(mechanism, c);
            let shared_ac = shard
                .resistance_program
                .presence_compartment_mask(a, true, None)
                & shard
                    .resistance_program
                    .presence_compartment_mask(c, true, None);
            let shared_bc = shard
                .resistance_program
                .presence_compartment_mask(b, true, None)
                & shard
                    .resistance_program
                    .presence_compartment_mask(c, true, None);
            if !eligible || shared_ac == 0 || shared_bc == 0 {
                return None;
            }
            Some((mechanism, a, b, c, donors[0].1, donors[1].1))
        })
        .expect("fixture requires two donors for one recipient");
    let m_bit = 1u64 << mechanism;
    hgt_push_infection(&mut shard, &program, 0, a, m_bit, 0);
    hgt_push_infection(&mut shard, &program, 0, b, m_bit, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, c, 0);
    reseed_hgt_index(&mut shard);
    shard.treatments.rebuild_activity_snapshot();
    let timestep = 26_000u64;
    let seed = (0u64..65_536)
        .find(|&seed| {
            hgt_accept_passes(&shard, timestep, seed, a, c, mechanism, true, true, false)
                && hgt_accept_passes(&shard, timestep, seed, b, c, mechanism, true, true, false)
        })
        .expect("a two-hop forcing seed must exist within the bounded search");
    shard.hgt_forced_candidate_positions_for_test = vec![(path_ac, 0), (path_bc, 0)];
    let (evaluations, transfers, _rejections, _checksum) =
        shard.progress_hgt_uniform(timestep, seed);
    assert!(
        evaluations >= 2,
        "both donors are natural candidates for the recipient"
    );
    assert_eq!(
        transfers, 1,
        "the second donor's transfer is suppressed live: exactly one accepted transfer"
    );
    assert_eq!(
        shard.microbiomes.mask(0, c),
        m_bit,
        "exactly the mechanism bit was published to the recipient's carriage"
    );
    shard.assert_hgt_donor_index_matches_state();
    assert!(
        shard
            .hgt_donor_index
            .as_ref()
            .expect("index")
            .has_mechanism(0, c, mechanism),
        "the flush published the recipient as a next-day donor"
    );
}

// Under `13e99a3`, an infection at or below INFECTION_EPS alone
// cannot establish recipient presence. When carriage is present,
// only that compartment receives the mechanism. Check both
// `has_presence` and `record_hgt_mechanism_in_present_compartments`.
#[test]
fn hgt_below_eps_recipient_publication_verdict() {
    let (mut shard, program) = hgt_one_person_shard();
    let chain = pick_hgt_chain(&shard);
    let m_bit = 1u64 << chain.mechanism;
    hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
    let record = hgt_push_infection(&mut shard, &program, 0, chain.b, 0, 0);
    shard.infections[chain.b].level[record] = INFECTION_EPS * 0.5;
    insert_route_test_microbiome(&mut shard, &program, 0, chain.c, 0);
    reseed_hgt_index(&mut shard);
    shard.treatments.rebuild_activity_snapshot();
    assert!(
        !shard.hgt_recipient_present(0, chain.b),
        "sub-EPS infection-only state is not recipient-present"
    );
    let timestep = 26_000u64;
    shard.hgt_forced_candidate_positions_for_test = vec![(chain.path_ab, 0)];
    let (_evaluations, transfers, _rejections, _checksum) = shard.progress_hgt_uniform(timestep, 7);
    assert_eq!(
        transfers, 0,
        "no transfer can commit to a recipient that is not present"
    );
    assert_eq!(
        shard.infections[chain.b].any_mask[record], 0,
        "no infection-compartment publication without presence"
    );
    // With carriage present, the recipient accepts — and the mechanism
    // lands ONLY in the carriage compartment.
    insert_route_test_microbiome(&mut shard, &program, 0, chain.b, 0);
    assert!(shard.hgt_recipient_present(0, chain.b));
    let seed = (0u64..65_536)
        .find(|&seed| {
            hgt_accept_passes(
                &shard,
                timestep,
                seed,
                chain.a,
                chain.b,
                chain.mechanism,
                true,
                true,
                false,
            )
        })
        .expect("a forcing seed must exist within the bounded search");
    let (_evaluations, transfers, _rejections, _checksum) =
        shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(transfers, 1, "the carriage-present recipient accepts");
    assert_eq!(
        shard.microbiomes.mask(0, chain.b),
        m_bit,
        "the mechanism landed in the carriage compartment"
    );
    assert_eq!(
        shard.infections[chain.b].any_mask[record], 0,
        "verdict: a sub-EPS infection receives no infection-compartment publication"
    );
    shard.assert_hgt_donor_index_matches_state();
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index
        .plane_of(chain.b, chain.mechanism)
        .expect("indexed pair");
    assert!(
        index.union_has(plane, 0),
        "the union plane gained the carriage-source membership"
    );
    assert!(
        !index.infection_source_has(plane, 0),
        "the infection-source plane did not gain a sub-EPS publication"
    );
}

// B's below-EPS infection puts it in the raw union without making it
// an eligible donor. A -> B adds M only to B's carriage under the
// official compartment rule. The new carriage bit must leave B
// ineligible for M until the phase flush. Only then can B -> C occur.
#[test]
fn hgt_below_eps_partial_completion_freezes_carriage_source() {
    let build = |freshen: bool| {
        let (mut shard, program) = hgt_one_person_shard();
        let chain = pick_hgt_chain(&shard);
        let m_bit = 1u64 << chain.mechanism;
        hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
        let record_b = hgt_push_infection(&mut shard, &program, 0, chain.b, m_bit, 0);
        shard.infections[chain.b].level[record_b] = INFECTION_EPS * 0.5;
        insert_route_test_microbiome(&mut shard, &program, 0, chain.b, 0);
        insert_route_test_microbiome(&mut shard, &program, 0, chain.c, 0);
        reseed_hgt_index(&mut shard);
        shard.treatments.rebuild_activity_snapshot();
        assert!(
            !shard.care_population.is_hospitalized(0),
            "fixture requires the community (non-hospitalized) envelope context"
        );
        shard.hgt_live_donor_lookup_for_test = freshen;
        let timestep = 26_000u64;
        let seed = find_hgt_chain_seed(
            &shard,
            &chain,
            timestep,
            (true, true, false),
            (false, false, false),
        );
        shard.hgt_forced_candidate_positions_for_test =
            vec![(chain.path_ab, 0), (chain.path_bc, 0)];
        (shard, chain, m_bit, record_b, timestep, seed)
    };

    // Mutation leg: a freshened source lookup makes same-day B -> C
    // observable; it must show C receiving M during D or it is vacuous.
    let (mut mutant, chain, m_bit, _record_b, timestep, seed) = build(true);
    let (_e, transfers_m, _r, _c) = mutant.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers_m, 2,
        "a freshened lookup must allow A -> B and B -> C during D"
    );
    assert!(
        mutant.microbiomes.mask(0, chain.c) & m_bit != 0,
        "mutation witness: same-day B -> C commits"
    );

    // Law leg.
    let (mut shard, chain, m_bit, record_b, timestep, seed) = build(false);
    let index = shard.hgt_donor_index.as_ref().expect("authority");
    let plane_b = index.plane_of(chain.b, chain.mechanism);
    assert!(
        index.union_has(plane_b.expect("pair"), 0),
        "the raw union contains B via the infection source"
    );
    assert!(
        !shard.hgt_donor_at_phase_start(0, plane_b, chain.b, chain.mechanism, m_bit),
        "a below-EPS infection without phase-start carriage is not an official M donor"
    );
    shard.assert_hgt_donor_index_matches_state();
    let (_e, transfers_d, rejections_d, _c) = shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(transfers_d, 1, "exactly A -> B commits during D");
    assert_eq!(
        shard.microbiomes.mask(0, chain.b),
        m_bit,
        "carriage-only partial publication"
    );
    assert_eq!(
        shard.infections[chain.b].any_mask[record_b], m_bit,
        "the below-EPS infection is unchanged (it already carried M)"
    );
    assert_eq!(
        shard.microbiomes.mask(0, chain.c) & m_bit,
        0,
        "the phase-added carriage bit does not make B an M donor during D"
    );
    assert!(
        rejections_d >= 1,
        "the frozen predicate rejected B as an M donor after the carriage raise"
    );
    shard.assert_hgt_donor_index_matches_state();
    let (_e, transfers_d1, _r, _c) = shard.progress_hgt_uniform(timestep + 1, seed);
    assert_eq!(transfers_d1, 1, "the second hop occurs on day D+1");
    assert!(
        shard.microbiomes.mask(0, chain.c) & m_bit != 0,
        "C receives M on day D+1"
    );
    shard.assert_hgt_donor_index_matches_state();
}

// Check per-compartment completion in both directions. When an
// active infection carries M and carriage lacks it, update carriage
// alone. In the reverse case, update infection alone. A duplicate
// with M in every eligible compartment must leave the scientific
// state unchanged and count no accepted transfer.
#[test]
fn hgt_partial_compartment_completion_matches_official() {
    let build_case = |b_infection_m: bool, b_carriage_m: bool| {
        let (mut shard, program) = hgt_one_person_shard();
        let chain = pick_hgt_chain(&shard);
        let m_bit = 1u64 << chain.mechanism;
        hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
        hgt_push_infection(
            &mut shard,
            &program,
            0,
            chain.b,
            if b_infection_m { m_bit } else { 0 },
            0,
        );
        insert_route_test_microbiome(
            &mut shard,
            &program,
            0,
            chain.b,
            if b_carriage_m { m_bit } else { 0 },
        );
        reseed_hgt_index(&mut shard);
        shard.treatments.rebuild_activity_snapshot();
        assert!(
            !shard.care_population.is_hospitalized(0),
            "fixture requires the community (non-hospitalized) envelope context"
        );
        let timestep = 26_000u64;
        let seed = (0u64..65_536)
            .find(|&seed| {
                hgt_accept_passes(
                    &shard,
                    timestep,
                    seed,
                    chain.a,
                    chain.b,
                    chain.mechanism,
                    true,
                    true,
                    true,
                )
            })
            .expect("a forcing seed must exist within the bounded search");
        shard.hgt_forced_candidate_positions_for_test = vec![(chain.path_ab, 0)];
        (shard, chain, m_bit, timestep, seed)
    };

    // Case (a): active infection already M, carriage lacks M ->
    // carriage only, one accepted transfer.
    let (mut shard, chain, m_bit, timestep, seed) = build_case(true, false);
    let (_e, transfers, _r, _c) = shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers, 1,
        "one accepted transfer, not one per compartment"
    );
    assert_eq!(
        shard.microbiomes.mask(0, chain.b),
        m_bit,
        "carriage received M"
    );
    assert_eq!(
        shard.infections[chain.b].any_mask[0], m_bit,
        "the infection already carried M: unchanged"
    );
    shard.assert_hgt_donor_index_matches_state();

    // Case (b): carriage already M, active infection lacks M ->
    // infection only, one accepted transfer.
    let (mut shard, chain, m_bit, timestep, seed) = build_case(false, true);
    let (_e, transfers, _r, _c) = shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers, 1,
        "one accepted transfer, not one per compartment"
    );
    assert_eq!(
        shard.infections[chain.b].any_mask[0], m_bit,
        "the infection received M"
    );
    assert_eq!(
        shard.microbiomes.mask(0, chain.b),
        m_bit,
        "carriage already carried M: unchanged"
    );
    shard.assert_hgt_donor_index_matches_state();

    // Case (c): true duplicate — every eligible present compartment
    // already carries M: no scientific change, no accepted transfer.
    let (mut shard, chain, m_bit, timestep, seed) = build_case(true, true);
    let (_e, transfers, _r, _c) = shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(
        transfers, 0,
        "true duplicate: no eligible compartment needs M"
    );
    assert_eq!(shard.infections[chain.b].any_mask[0], m_bit);
    assert_eq!(shard.microbiomes.mask(0, chain.b), m_bit);
    assert!(
        shard.hgt_buffered_index_updates.is_empty(),
        "no scientific change means no buffered index update"
    );
    shard.assert_hgt_donor_index_matches_state();
}

// Direct commits outside a transaction update the index immediately.
// Cover above-EPS infection alone, carriage alone and the sub-EPS
// case. None of these callers should queue a buffered update.
#[test]
fn hgt_direct_commit_updates_index_immediately() {
    let commit = |shard: &mut GenotypeShard, bacteria: usize, bit: u64| {
        let mut recipient = shard
            .hgt_bacteria_state(0, bacteria)
            .expect("fixture state must be visible");
        recipient.added_mask = bit;
        shard.hgt_state_scratch.clear();
        shard.hgt_state_scratch.push(recipient);
        shard.commit_hgt_transfers(0);
    };
    let chain_fixture = || {
        let (shard, program) = hgt_one_person_shard();
        let chain = pick_hgt_chain(&shard);
        ((shard, program), chain)
    };
    // (i) Above-EPS infection-only recipient: immediate infection
    // publication and immediate index membership.
    let ((mut shard, program), chain) = chain_fixture();
    let m_bit = 1u64 << chain.mechanism;
    hgt_push_infection(&mut shard, &program, 0, chain.a, 0, 0);
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_ne!(
        shard.infections[chain.a].any_mask[0] & m_bit,
        0,
        "infection publication is immediate"
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index.plane_of(chain.a, chain.mechanism).expect("pair");
    assert!(
        index.union_has(plane, 0) && index.infection_source_has(plane, 0),
        "direct commits update the index immediately"
    );
    assert!(shard.hgt_buffered_index_updates.is_empty());
    // (ii) Carriage-only recipient: immediate union membership without
    // an infection source.
    let ((mut shard, program), chain) = chain_fixture();
    insert_route_test_microbiome(&mut shard, &program, 0, chain.a, 0);
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_eq!(shard.microbiomes.mask(0, chain.a), m_bit);
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index.plane_of(chain.a, chain.mechanism).expect("pair");
    assert!(index.union_has(plane, 0));
    assert!(!index.infection_source_has(plane, 0));
    assert!(shard.hgt_buffered_index_updates.is_empty());
    // (iii) Sub-EPS infection-only recipient: the verdict holds for
    // direct callers too — no publication, no index change.
    let ((mut shard, program), chain) = chain_fixture();
    let record = hgt_push_infection(&mut shard, &program, 0, chain.a, 0, 0);
    shard.infections[chain.a].level[record] = INFECTION_EPS * 0.5;
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_eq!(
        shard.infections[chain.a].any_mask[record], 0,
        "verdict: no infection-compartment publication at or below EPS"
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index.plane_of(chain.a, chain.mechanism).expect("pair");
    assert!(!index.union_has(plane, 0));
    assert!(shard.hgt_buffered_index_updates.is_empty());
    // (iv) Partial completion for a direct caller: active infection
    // already M, carriage lacks M -> carriage only, immediate index
    // consistency.
    let ((mut shard, program), chain) = chain_fixture();
    hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, chain.a, 0);
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_eq!(
        shard.microbiomes.mask(0, chain.a),
        m_bit,
        "carriage receives M"
    );
    assert_eq!(
        shard.infections[chain.a].any_mask[0], m_bit,
        "the infection already carried M: unchanged"
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index.plane_of(chain.a, chain.mechanism).expect("pair");
    assert!(index.union_has(plane, 0) && index.infection_source_has(plane, 0));
    assert!(shard.hgt_buffered_index_updates.is_empty());
    // (v) Partial completion for a direct caller: carriage already M,
    // active infection lacks M -> infection only, immediate
    // infection-source insert.
    let ((mut shard, program), chain) = chain_fixture();
    hgt_push_infection(&mut shard, &program, 0, chain.a, 0, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, chain.a, m_bit);
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_eq!(
        shard.infections[chain.a].any_mask[0], m_bit,
        "infection receives M"
    );
    assert_eq!(
        shard.microbiomes.mask(0, chain.a),
        m_bit,
        "carriage already carried M: unchanged"
    );
    let index = shard.hgt_donor_index.as_ref().expect("index");
    let plane = index.plane_of(chain.a, chain.mechanism).expect("pair");
    assert!(index.union_has(plane, 0) && index.infection_source_has(plane, 0));
    assert!(shard.hgt_buffered_index_updates.is_empty());
    // (vi) True duplicate for a direct caller: every eligible
    // compartment already carries M, so nothing changes anywhere.
    let ((mut shard, program), chain) = chain_fixture();
    hgt_push_infection(&mut shard, &program, 0, chain.a, m_bit, 0);
    insert_route_test_microbiome(&mut shard, &program, 0, chain.a, m_bit);
    reseed_hgt_index(&mut shard);
    commit(&mut shard, chain.a, m_bit);
    assert_eq!(shard.infections[chain.a].any_mask[0], m_bit);
    assert_eq!(shard.microbiomes.mask(0, chain.a), m_bit);
    assert!(shard.hgt_buffered_index_updates.is_empty());
}

// In a separate process with only `AMR_V3_HGT_DONOR_FRONTIER=0` set
// and no INDEX override, check that the constructor supplies the donor
// index before any reseeding. Exercise that index on D and D+1. The
// suite runs both selector configurations. This dense-only check skips
// the frontier process.
#[test]
fn hgt_dense_production_construction_owns_authority_and_runs_chain() {
    if hgt_donor_frontier_enabled() {
        eprintln!("dense-route guard: skipped in a frontier process");
        return;
    }
    let (shard, _program) = hgt_one_person_shard();
    assert!(
        shard.hgt_donor_index.is_some(),
        "production construction must own the donor authority with \
         AMR_V3_HGT_DONOR_FRONTIER=0 and no INDEX override"
    );
    drop(shard);
    let (mut shard, chain, m_bit, timestep, seed) = hgt_chain_fixture(false);
    shard.assert_hgt_donor_index_matches_state();
    let (evaluations_d, transfers_d, rejections_d, _checksum_d) =
        shard.progress_hgt_uniform(timestep, seed);
    assert_eq!(transfers_d, 1, "A -> B commits on the dense route");
    assert_eq!(
        shard.microbiomes.mask(0, chain.c) & m_bit,
        0,
        "the same-day block holds on the dense route"
    );
    assert!(
        evaluations_d >= 2 && rejections_d >= 1,
        "the dense selector enumerated the B -> C candidate and the frozen predicate rejected it"
    );
    let (_e, transfers_d1, _r, _c) = shard.progress_hgt_uniform(timestep + 1, seed);
    assert_eq!(transfers_d1, 1, "the second hop occurs on day D+1");
    assert!(
        shard.microbiomes.mask(0, chain.c) & m_bit != 0,
        "C receives M on day D+1 on the dense route"
    );
    shard.assert_hgt_donor_index_matches_state();
}

#[test]
fn hgt_group_dispatch_matches_each_independent_path_and_draw() {
    let people = 8_193;
    let (shard, _) = hgt_shard_with_people(people, false);
    let index = shard.hgt_donor_index.as_ref().unwrap();
    let mut skipped = 0;
    let mut selected = 0;
    for phase in 0..64 {
        let seed = splitmix64(phase);
        let mut cursor = HgtFrontierCursor::default();
        for (i, path) in shard
            .resistance_program
            .hgt_envelope_paths()
            .iter()
            .enumerate()
        {
            let count = index.frontier_len(path.donor_bacteria as usize, path.mechanism as usize);
            let key = seed
                ^ (path.donor_bacteria as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
                ^ (path.recipient_bacteria as u64).wrapping_mul(0xD6E8_FD93_3C8D_4F13)
                ^ (path.mechanism as u64).wrapping_mul(0x94D0_49BB_1331_11EB);
            let streams = [
                splitmix64(key ^ 0x243F_6A88_85A3_08D3),
                splitmix64(key ^ 0x1319_8A2E_0370_7344),
                splitmix64(key ^ 0xA409_3822_299F_31D0),
            ];
            let probability = [
                path.baseline_probability,
                path.hospital_correction_probability,
                path.antibiotic_correction_max_probability,
            ];
            let first: [usize; 3] = std::array::from_fn(|j| {
                let p = probability[j];
                if p <= 0.0 {
                    count
                } else {
                    hgt_geometric_failures_log(streams[j], p, 1.0 / (-p).ln_1p()).min(count)
                }
            });
            if first.iter().all(|&gap| gap >= count) {
                skipped += 1;
                continue;
            }
            let work = shard.next_hgt_frontier_path(&mut cursor, seed).unwrap();
            assert_eq!(work.path_idx, i);
            assert_eq!(cursor.donor_count, count);
            assert_eq!(work.path_seed, key);
            assert_eq!(work.streams, streams);
            assert_eq!(work.first, first);
            selected += 1;
        }
        assert!(shard.next_hgt_frontier_path(&mut cursor, seed).is_none());
    }
    assert!(skipped > 0 && selected > 0);
}

/// Lends the shard's ordinal filter for one phase, projects the donor plane of
/// `(donor, mechanism)` with the shard's own loader and checks the decision on
/// every ordinal against select and the streams' predicates. A `ready`
/// projection must admit exactly the members of each set, and each set must
/// both admit and reject; otherwise the phase must have declined to project,
/// admitting every ordinal and charging nothing.
fn assert_hgt_ordinal_decisions(
    shard: &mut GenotypeShard,
    donor: usize,
    mechanism: usize,
    ready: bool,
) {
    let mut filter = shard
        .hgt_donor_index
        .as_mut()
        .expect("index")
        .begin_ordinal_filter();
    let index = shard.hgt_donor_index.as_ref().expect("index");
    filter.enter_plane(index.plane_of(donor, mechanism));
    shard.project_hgt_ordinal_filter(&mut filter);
    let mut seen = [[false; 2]; 2];
    for ordinal in 0..index.frontier_len(donor, mechanism) {
        let person = index.select(donor, mechanism, ordinal).expect("donor") as usize;
        for set in [HGT_FILTER_HOSPITALIZED, HGT_FILTER_PRESSURE] {
            let admitted = filter.may_contain(set, ordinal);
            if ready {
                let member = match set {
                    HGT_FILTER_HOSPITALIZED => shard.care_population.is_hospitalized(person),
                    _ => shard.hgt_antibiotic_pressure(person),
                };
                assert_eq!(
                    admitted, member,
                    "set {set} misjudged donor {person} at ordinal {ordinal}"
                );
            }
            seen[set][usize::from(admitted)] = true;
        }
    }
    assert_eq!(
        seen,
        [[ready, true]; 2],
        "decisions seen in each set as [rejected, admitted]"
    );
    if !ready {
        assert!(!filter.charge_discarded_select());
    }
    let index = shard.hgt_donor_index.as_mut().expect("index");
    index.end_ordinal_filter(filter);
}

// A correction stream stops resolving the donor ordinals that the ordinal
// filter proves are outside the stream's set. Inpatients and pressured people
// change before every phase, identically in two twin shards. In any selector
// process, the filtered twin's own loader must then project exact decisions
// for the new sets, so no phase can pass on another's, and a stale activity
// snapshot must keep it from projecting at all. Every phase must also match,
// result for result, the twin whose streams resolve each ordinal they draw:
// the frontier selector has to project along the way, while the dense
// selector never consults the filter.
#[test]
fn hgt_ordinal_filter_matches_resolving_every_correction_ordinal() {
    const PEOPLE: usize = 12_000;
    let build = |resolve_every_ordinal: bool| {
        let (mut shard, program) = hgt_shard_with_people(PEOPLE, true);
        // The path whose correction streams draw donor ordinals most often.
        let carried = |bacteria: u8| program.has_microbiome_compartment(bacteria as usize);
        let paths = shard.resistance_program.hgt_envelope_paths();
        let path = paths
            .iter()
            .filter(|path| carried(path.donor_bacteria))
            .filter(|path| carried(path.recipient_bacteria))
            .max_by(|a, b| a.probability.total_cmp(&b.probability))
            .copied()
            .expect("fixture requires an HGT path between carried bacteria");
        assert!(path.hospital_correction_probability > 0.0);
        assert!(path.antibiotic_correction_max_probability > 0.0);
        let donor = path.donor_bacteria as usize;
        let recipient = path.recipient_bacteria as usize;
        let bit = 1u64 << path.mechanism;
        for person in 0..PEOPLE {
            if person % 4 != 3 {
                insert_route_test_microbiome(&mut shard, &program, person, donor, bit);
            }
            if person % 2 == 0 {
                insert_route_test_microbiome(&mut shard, &program, person, recipient, 0);
            }
        }
        reseed_hgt_index(&mut shard);
        let index = shard.hgt_donor_index.as_mut().expect("index");
        index.resolve_every_ordinal_for_test(resolve_every_ordinal);
        (shard, donor, path.mechanism as usize)
    };
    // Each phase admits an eighth of the people, discharges those the phase
    // before admitted, and moves every treated person across the pressure
    // level, so both sets gain and lose donors from one phase to the next.
    let reshuffle = |shard: &mut GenotypeShard, phase: usize| {
        for person in 0..PEOPLE {
            match (person + phase) % 8 {
                0 => {
                    shard.care_population.admit(person, 26_000);
                }
                1 => {
                    let age = shard.age_days_at_anchor_by_person[person];
                    shard.care_population.discharge(person, age);
                }
                _ => {}
            }
            if person % 3 == 0 {
                let pressured = (person / 3 + phase) % 2 == 0;
                // Refreshing a current drug leaves the exposure level unchanged.
                if phase > 0 {
                    shard.treatments.stop(person, 0).unwrap();
                }
                let level = if pressured { 1.0 } else { 0.25 };
                assert_eq!(
                    shard.treatments.start(person, 0, 0, level),
                    TreatmentStartOutcome::Started
                );
            }
        }
        shard.treatments.rebuild_activity_snapshot();
        assert_eq!(shard.hgt_antibiotic_pressure(0), phase % 2 == 0);
        assert_eq!(shard.hgt_antibiotic_pressure(9), phase % 2 != 0);
    };
    let projections = |shard: &GenotypeShard| {
        let index = shard.hgt_donor_index.as_ref().expect("index");
        index.ordinal_projections_for_test()
    };
    let (mut filtered, donor, mechanism) = build(false);
    let (mut resolved, ..) = build(true);
    let seed = 0xA4D3_2C1B_9E80_7F65;
    let mut phase_projections = 0;
    for (phase, timestep) in (26_000..26_006).enumerate() {
        reshuffle(&mut filtered, phase);
        reshuffle(&mut resolved, phase);
        assert_hgt_ordinal_decisions(&mut filtered, donor, mechanism, true);
        let before = projections(&filtered);
        let expected = resolved.progress_hgt_uniform(timestep, seed);
        let observed = filtered.progress_hgt_uniform(timestep, seed);
        assert!(expected.0 > 0, "the fixture must draw HGT candidates");
        assert_eq!(
            observed, expected,
            "ordinal filtering changed the HGT phase at timestep {timestep}"
        );
        phase_projections += projections(&filtered) - before;
    }
    assert_eq!(projections(&resolved), 0);
    assert_eq!(
        phase_projections > 0,
        hgt_donor_frontier_enabled(),
        "the frontier selector, and only it, drives the filter past its break-even"
    );

    // Treat a previously untreated donor after the rebuild. With a stale
    // snapshot the phase must resolve every ordinal by select.
    assert_eq!(
        filtered.treatments.start(1, 0, 0, 1.0),
        TreatmentStartOutcome::Started
    );
    assert!(!filtered.treatments.activity_snapshot_is_current());
    assert_hgt_ordinal_decisions(&mut filtered, donor, mechanism, false);
}

// Contract C: fixed (timestep, seed, state) replays the phase
// deterministically.
#[test]
fn hgt_phase_replays_deterministically() {
    let run = || {
        let (mut shard, _chain, _m_bit, timestep, seed) = hgt_chain_fixture(false);
        shard.progress_hgt_uniform(timestep, seed)
    };
    let first = run();
    let second = run();
    assert_eq!(first, second, "the phase replays byte-identically");
}

// Contract C (same-partition replay): a fixed two-worker runtime
// replays the full epoch — including every HGT phase — byte-identically.
// This is NOT cross-partition evidence: path seeds and frontier
// membership are shard-local by the declared v3 counter-key contract,
// so one-worker versus multiworker equality is neither established nor
// claimed here. The run checksum mixes each pass's HGT transfer
// fingerprint, so equality covers the HGT phase exactly.
#[test]
fn hgt_multiworker_runtime_replays_identically() {
    let build_config = || GenotypeEpochRuntimeConfig {
        people: 16_384,
        worker_count: 2,
        initialization: GenotypeEpochInitialization::SyntheticStress,
        carriage_stride: 5,
        infection_stride: 1_024,
        mechanism_event_stride: 64,
        treatment_infection_stride: 4,
        active_drugs_per_treatment: 2,
        immune_clearance: true,
        steady_state_clearance_replacement: true,
        acquisition_events: true,
        microbiome_clearance: true,
        clinical_progression: true,
        testing: true,
        hospitalization: true,
        acquisition_disruption_tier_width: 0.5,
        acquisition_disruption_tier_count: 64,
        profile_reclaim_stride: 8,
        native_summary_reduce: false,
        pin_workers: false,
        worker_cpu_ids: None,
        worker_population_weights: None,
    };
    let run_config = || GenotypeEpochRunConfig {
        passes: 6,
        epoch_start: 25_550,
        seed: 0x8610_D0A0_5EED_CAFE,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    };
    let first = GenotypeEpochRuntime::new(build_config()).run(run_config());
    let second = GenotypeEpochRuntime::new(build_config()).run(run_config());
    assert_eq!(
        first.hgt_mechanism_evaluations, second.hgt_mechanism_evaluations,
        "HGT candidate evaluations must replay identically across two workers"
    );
    assert_eq!(
        first.hgt_transfers, second.hgt_transfers,
        "accepted HGT transfers must replay identically across two workers"
    );
    assert_eq!(
        first.checksum, second.checksum,
        "the whole-epoch checksum (which mixes every HGT pass) must replay identically"
    );
    assert!(
        first.hgt_mechanism_evaluations > 0,
        "the fixture must exercise the HGT phase (evaluations={} transfers={})",
        first.hgt_mechanism_evaluations,
        first.hgt_transfers
    );
}

// This ignored probe measures the structure of the single-index HGT
// path on a synthetic 100k-person stress fixture. Run explicitly with
// `cargo test --release --lib hgt_phase_structural_cost_probe --
// --ignored --nocapture`. It compares v3 paths only. It cannot establish
// calibration, v1 parity, whole-model throughput, release benchmark
// results or peak performance.
#[test]
#[ignore]
fn hgt_phase_structural_cost_probe() {
    let people = 100_000usize;
    let selector = if hgt_donor_frontier_enabled() {
        "frontier"
    } else {
        "dense"
    };
    let (mut shard, _program) = hgt_shard_with_people(people, false);
    shard.treatments.rebuild_activity_snapshot();
    let (plane_count, index_payload_bytes, memberships) = {
        let index = shard.hgt_donor_index.as_ref().expect("index");
        let plane_count = index.indexed_mechanism_planes();
        let words = people.div_ceil(64).max(1);
        let blocks = words.div_ceil(64).max(1);
        let superblocks = blocks.div_ceil(64).max(1);
        // Plane payload only: union + infection-source bitplanes plus
        // per-plane counts. Excludes Vec header/metadata words, the
        // pair->plane table, alignment padding, and allocator overhead.
        let index_payload_bytes = plane_count * (2 * 8 * words + 2 * blocks + 4 * superblocks + 4);
        let mut seen = std::collections::BTreeSet::new();
        let mut memberships = 0usize;
        for path in shard.resistance_program.hgt_envelope_paths() {
            let pair = (path.donor_bacteria as usize, path.mechanism as usize);
            if seen.insert(pair) {
                memberships += index.frontier_len(pair.0, pair.1);
            }
        }
        (plane_count, index_payload_bytes, memberships)
    };
    let start = std::time::Instant::now();
    let (evaluations_1, transfers_1, rejections_1, _checksum_1) =
        shard.progress_hgt_uniform(26_000, 0xA4D3_2C1B_9E80_7F65);
    let phase_1 = start.elapsed();
    let start = std::time::Instant::now();
    let (evaluations_2, transfers_2, rejections_2, _checksum_2) =
        shard.progress_hgt_uniform(26_001, 0xA4D3_2C1B_9E80_7F65);
    let phase_2 = start.elapsed();
    let scratch_len_hw = shard.hgt_candidate_scratch_high_water_for_test;
    let scratch_capacity_bytes = shard.hgt_candidate_scratch_capacity_high_water_for_test * 4;
    let buffered_len_hw = shard.hgt_buffered_index_high_water_for_test;
    let buffered_capacity_hw = shard.hgt_buffered_capacity_high_water_for_test;
    let buffered_retained_capacity_bytes =
        buffered_capacity_hw * std::mem::size_of::<BufferedHgtIndexUpdate>();
    eprintln!(
        "Donor index structure (selector={selector}): people={people} \
         donor_planes={plane_count} \
         transition_index_plane_payload_bytes={index_payload_bytes} \
         (excludes Vec headers, pair->plane table, alignment, allocator overhead) \
         donor_memberships={memberships} \
         added_fixed_qp_bytes=0 full_population_snapshot_rebuild_scans=0 \
         candidate_scratch_len_high_water={scratch_len_hw} \
         candidate_scratch_capacity_bytes={scratch_capacity_bytes} \
         buffered_record_size={} buffered_len_high_water={buffered_len_hw} \
         buffered_capacity_high_water={buffered_capacity_hw} \
         buffered_retained_capacity_bytes={buffered_retained_capacity_bytes} \
         carriage_raises_high_water={} \
         phase_1={phase_1:?} evaluations_1={evaluations_1} \
         rejections_1={rejections_1} transfers_1={transfers_1} \
         phase_2={phase_2:?} evaluations_2={evaluations_2} \
         rejections_2={rejections_2} transfers_2={transfers_2}",
        std::mem::size_of::<BufferedHgtIndexUpdate>(),
        shard.hgt_carriage_raises_high_water_for_test,
    );
    if selector == "dense" {
        eprintln!(
            "note: dense geometric sampling has a population-sized domain and \
             expected O(pP) candidate work per path even though the sampler jumps \
             over positions rather than literally visiting every person"
        );
    }
    assert!(plane_count > 0, "fixture requires indexed donor planes");
    assert!(memberships > 0, "synthetic stress must populate donors");
    assert!(
        buffered_len_hw <= (transfers_1 + transfers_2) as usize,
        "buffered index work is bounded by accepted transfers (O(T))"
    );
}
