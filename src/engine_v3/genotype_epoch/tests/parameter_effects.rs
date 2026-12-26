use super::*;

// ------------------------------------------------------------------
// EQ-01 P3: the original model's MDR-TB multidrug bonus (G2) and
// drug-assisted carriage clearance (G1), exercised through the
// production `apply_activity` / `progress_infections` stages. Expected
// values are re-derived from upstream `775ab76` arithmetic and configured
// literals (src/rules/mod.rs:6454-6593; src/config.rs:3777-3779, :11771),
// never copied from v3 output.
// ------------------------------------------------------------------

const EQ01_P3_DAY: u64 = 95 * 365;

const EQ01_P3_BLOODSTREAM: u8 = 4;

/// Upstream 775ab76 src/config.rs:3778-3779.
const EQ01_P3_SYNERGY_MULTIPLIER: f64 = 2.5;

const EQ01_P3_BACKGROUND_EFFECTIVENESS: f64 = 0.8;

fn eq01_p3_drug(name: &str) -> usize {
    DRUG_SHORT_NAMES
        .iter()
        .position(|&drug| drug == name)
        .unwrap_or_else(|| panic!("{name} must exist"))
}

/// One-worker shard with a coherent empty person state, no steady-state
/// replacement, and de novo infection emergence disabled so the activity
/// stage cannot change a fixture's (susceptible) resistance profile.
fn eq01_p3_shard(people: usize) -> (GenotypeShard, Arc<V3ScientificProgram>) {
    let (mut shard, program) = reference_route_test_shard(people);
    reset_route_test_state(
        &mut shard,
        people,
        program.bacteria_count(),
        program.mechanism_count(),
    );
    reset_route_test_care(&mut shard, people);
    shard.clinically_infected_people = 0;
    shard.acquisition_population = AcquisitionPopulation::new(
        0,
        vec![AcquisitionPersonContext::new(0, 0, false); people],
        vec![0.0; people],
        program.bacteria_count(),
        &shard.acquisition_envelopes,
    );
    shard.steady_state_clearance_replacement = false;
    let mut resistance = (*shard.resistance_program).clone();
    resistance.disable_infection_de_novo_emergence_for_test();
    shard.resistance_program = Arc::new(resistance);
    (shard, program)
}

fn eq01_p3_set_g1_probability(shard: &mut GenotypeShard, probability: f64) {
    let mut resistance = (*shard.resistance_program).clone();
    resistance.set_drug_assisted_carriage_clearance_probability_for_test(probability);
    shard.resistance_program = Arc::new(resistance);
}

/// An above-epsilon susceptible infection (level 1.0, zero growth, unit
/// response) with its production owner links and infected-pair bit.
fn eq01_p3_infection(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    syndrome: u8,
    eligible_day: u32,
) -> usize {
    let record = push_route_test_infection_with_syndrome(
        shard,
        program,
        person,
        bacteria,
        0,
        syndrome,
        eligible_day,
    );
    shard
        .acquisition_population
        .set_infected(bacteria, person, true);
    record
}

/// Same-bacterium carriage committed through the production commit path,
/// with the owned record's carrier flag set (callers seed the context
/// stocks afterwards).
fn eq01_p3_carriage(
    shard: &mut GenotypeShard,
    program: &V3ScientificProgram,
    person: usize,
    bacteria: usize,
    record: usize,
    day: u64,
) {
    let profile = shard
        .microbiome_genotypes
        .activate_mask(program, bacteria, 0);
    shard.commit_microbiome_acquisition(
        person,
        bacteria,
        0,
        profile,
        (day - 10) as u32,
        MICROBIOME_EVENT_UNSCHEDULED,
        day - 1,
        0x0E01_93C0,
        false,
        false,
        None,
    );
    shard.infections[bacteria].clinical_flags[record] |= INFECTION_CARRIER;
}

fn eq01_p3_start_drugs(shard: &mut GenotypeShard, person: usize, drugs: &[usize]) {
    eq01_p3_start_drugs_on(shard, person, drugs, 0);
}

fn eq01_p3_start_drugs_on(shard: &mut GenotypeShard, person: usize, drugs: &[usize], day: u32) {
    for &drug in drugs {
        let _ = shard.treatments.start(
            person,
            drug,
            day,
            crate::config::reference_inputs_for_test()
                .drug
                .initial_level(drug),
        );
    }
}

/// Independent explicit activity of a susceptible infection at the drugs'
/// configured initial levels: potency * level * penetration * (1 - 0),
/// summed in canonical drug order (upstream applied-activity sum).
fn eq01_p3_explicit_activity(bacteria: usize, syndrome: usize, drugs: &[usize]) -> f64 {
    let store = crate::config::reference_inputs_for_test();
    let mut sorted = drugs.to_vec();
    sorted.sort_unstable();
    let mut total = 0.0f64;
    for drug in sorted {
        total += store.drug_bacteria.potency(bacteria, drug)
            * store.drug.initial_level(drug)
            * store.syndrome.drug_penetration(syndrome, drug)
            * (1.0 - 0.0 / store.globals.max_resistance_level);
    }
    total
}

/// Upstream `(total + (total * (multiplier - 1) + background * era))`.
fn eq01_p3_effect_with_bonus(explicit: f64, era_factor: f64) -> f64 {
    explicit
        + ((explicit * (EQ01_P3_SYNERGY_MULTIPLIER - 1.0))
            + EQ01_P3_BACKGROUND_EFFECTIVENESS * era_factor)
}

#[test]
fn eq01_p3_g2_bonus_enters_only_the_scientific_mdr_tb_effect() {
    let people = 4usize;
    let (mut shard, program) = eq01_p3_shard(people);
    let tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let linezolid = eq01_p3_drug("linezolid");
    let amikacin = eq01_p3_drug("amikacin");
    let day = EQ01_P3_DAY;
    let syndrome = usize::from(EQ01_P3_BLOODSTREAM);
    // Person 0: an eligible MDR-TB infection on two qualifying drugs.
    let tb_record = eq01_p3_infection(&mut shard, &program, 0, tb, EQ01_P3_BLOODSTREAM, 0);
    // Person 1: the same two drugs against E. coli.
    let ecoli_record = eq01_p3_infection(
        &mut shard,
        &program,
        1,
        escherichia_coli,
        EQ01_P3_BLOODSTREAM,
        0,
    );
    // Person 2: an MDR-TB infection acquired today (activity-ineligible).
    let fresh_record = eq01_p3_infection(
        &mut shard,
        &program,
        2,
        tb,
        EQ01_P3_BLOODSTREAM,
        (day + 1) as u32,
    );
    // Person 3: an MDR-TB infection on one qualifying drug.
    let single_record = eq01_p3_infection(&mut shard, &program, 3, tb, EQ01_P3_BLOODSTREAM, 0);
    for person in 0..3 {
        eq01_p3_start_drugs(&mut shard, person, &[linezolid, amikacin]);
    }
    eq01_p3_start_drugs(&mut shard, 3, &[linezolid]);
    shard.treatments.rebuild_activity_snapshot();

    let (_, _, deferred_records, _, applications) = shard.apply_activity(day, 0x0E01_93A1);
    assert_eq!(deferred_records, 1, "only person 2's record is deferred");
    assert_eq!(
        applications, 2,
        "the eligible two-drug MDR-TB record and the same-day MDR-TB record"
    );
    for record in [tb_record, fresh_record, single_record] {
        let profile = shard
            .infection_genotypes
            .profile(tb, shard.infections[tb].profile[record]);
        assert!(profile.iter().all(|&value| value == 0.0));
    }

    let explicit = eq01_p3_explicit_activity(tb, syndrome, &[linezolid, amikacin]);
    assert_eq!(
        shard.infections[tb].antibiotic_effect[tb_record].to_bits(),
        eq01_p3_effect_with_bonus(explicit, 1.0).to_bits(),
        "two qualifying drugs: the explicit activity plus both bonus terms"
    );
    assert_eq!(
        shard.infections[escherichia_coli].antibiotic_effect[ecoli_record].to_bits(),
        eq01_p3_explicit_activity(escherichia_coli, syndrome, &[linezolid, amikacin]).to_bits(),
        "a non-TB infection never receives the term"
    );
    assert_eq!(
        shard.infections[tb].antibiotic_effect[fresh_record].to_bits(),
        eq01_p3_effect_with_bonus(0.0, 1.0).to_bits(),
        "upstream's acquisition-day update has zero stored activity, so a qualifying \
         same-day record receives exactly the era-scaled background term"
    );
    assert_eq!(
        shard.infections[tb].antibiotic_effect[single_record].to_bits(),
        eq01_p3_explicit_activity(tb, syndrome, &[linezolid]).to_bits(),
        "one qualifying drug keeps only its explicit activity"
    );

    // The applied-activity output planes are the stored per-drug values
    // (upstream applied observation); neither bonus term enters them.
    let stored = |drug: usize| {
        let store = crate::config::reference_inputs_for_test();
        half::f16::from_f64(
            store.drug_bacteria.potency(tb, drug)
                * (store.drug.initial_level(drug)
                    * store.syndrome.drug_penetration(syndrome, drug))
                * 1.0,
        )
        .to_f64()
    };
    let mut expected_applied = 0.0f64;
    for drug in [linezolid.min(amikacin), linezolid.max(amikacin), linezolid] {
        expected_applied += stored(drug);
    }
    assert_eq!(
        shard.activity_sum_by_bacteria[tb].to_bits(),
        expected_applied.to_bits(),
        "the applied-activity output excludes the bonus"
    );
}

#[test]
fn eq01_p3_g2_bonus_follows_the_era_boundaries_through_the_activity_stage() {
    let tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let linezolid = eq01_p3_drug("linezolid");
    let amikacin = eq01_p3_drug("amikacin");
    let explicit =
        eq01_p3_explicit_activity(tb, usize::from(EQ01_P3_BLOODSTREAM), &[linezolid, amikacin]);
    for (day, era_factor) in [
        (14 * 365 - 1, 0.01),
        (14 * 365, 0.3),
        (36 * 365 - 1, 0.3),
        (36 * 365, 1.0),
    ] {
        let (mut shard, program) = eq01_p3_shard(1);
        let record = eq01_p3_infection(&mut shard, &program, 0, tb, EQ01_P3_BLOODSTREAM, 0);
        eq01_p3_start_drugs(&mut shard, 0, &[linezolid, amikacin]);
        shard.treatments.rebuild_activity_snapshot();
        shard.apply_activity(day, 0x0E01_93A2);
        assert_eq!(
            shard.infections[tb].antibiotic_effect[record].to_bits(),
            eq01_p3_effect_with_bonus(explicit, era_factor).to_bits(),
            "day {day}: 1930 + day / 365 places the background era"
        );
    }
}

#[test]
fn eq01_p3_g2_bonus_precedes_response_and_load_scaling_in_the_level_step() {
    // Upstream `daily_mdr_tb_eligibility_precedes_response_and_bacterial_load_scaling`:
    // the level step scales (explicit + bonus) by the response multiplier
    // and min(level, 1).
    let tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let linezolid = eq01_p3_drug("linezolid");
    let amikacin = eq01_p3_drug("amikacin");
    let total = eq01_p3_effect_with_bonus(
        eq01_p3_explicit_activity(tb, usize::from(EQ01_P3_BLOODSTREAM), &[linezolid, amikacin]),
        1.0,
    );
    for (burden, response) in [(1.0, 0.001), (0.5, 0.001), (0.5, 0.005)] {
        let (mut shard, program) = eq01_p3_shard(1);
        shard.immune_clearance = false;
        let record = eq01_p3_infection(&mut shard, &program, 0, tb, EQ01_P3_BLOODSTREAM, 0);
        shard.infections[tb].level[record] = burden;
        shard.infections[tb].response_multiplier[record] = response;
        eq01_p3_start_drugs(&mut shard, 0, &[linezolid, amikacin]);
        shard.treatments.rebuild_activity_snapshot();
        shard.seed_infection_context_stocks();
        shard.apply_activity(EQ01_P3_DAY, 0x0E01_93A3);
        let report = shard.progress_infections(EQ01_P3_DAY, 0x0E01_93A4);
        assert_eq!(report.clearance_candidates, 0);
        let max_level = program.bacteria_max_level()[tb];
        let expected = (burden + 0.0 - total * response * burden.min(1.0))
            .max(0.0)
            .min(max_level);
        assert!(expected > INFECTION_EPS);
        assert_eq!(
            shard.infections[tb].level[record].to_bits(),
            expected.to_bits(),
            "burden {burden}, response {response}"
        );
    }
}

#[test]
fn eq01_p3_infection_clearance_is_drug_assisted_truth_table() {
    // Upstream src/rules/mod.rs:6526-6560: immune first, then a strict
    // 1e-6 adjusted-effect threshold, only for a retiring positive episode.
    let above = f64::from_bits(1e-6f64.to_bits() + 1);
    for (previous, next, immune, total, response, expected) in [
        (1.0, 0.0, false, 2.0, 1.0, true),
        (1.0, 0.0, true, 2.0, 1.0, false),
        (1.0, 0.0, false, 1e-6, 1.0, false),
        (1.0, 0.0, false, above, 1.0, true),
        (1.0, 0.0, false, 5e-7, 1.0, false),
        (1.0, 0.0, false, 0.0, 1.0, false),
        (1.0, 0.25, false, 2.0, 1.0, false),
        (0.0, 0.0, false, 2.0, 1.0, false),
        // min(previous, 1) and the response multiplier enter the effect.
        (0.5, 0.0, false, 1.5e-6, 1.0, false),
        (0.5, 0.0, false, 2.5e-6, 1.0, true),
        (1.0, 0.0, false, 2.0e-6, 0.5, false),
        (4.0, 0.0, false, 2.0e-6, 1.0, true),
    ] {
        assert_eq!(
            infection_clearance_is_drug_assisted(previous, next, immune, total, response),
            expected,
            "previous {previous}, next {next}, immune {immune}, total {total}, response {response}"
        );
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Eq01P3Route {
    Immune,
    DrugEffectAboveThreshold,
    DrugEffectBelowThreshold,
    NoRetirement,
}

struct Eq01P3G1Outcome {
    retired: bool,
    report: InfectionProgressReport,
    carriage_present: bool,
    carriage_flag: bool,
    clearance_due: Option<u32>,
    clearance_events: u64,
    off_drug_clearances: u64,
}

fn eq01_p3_g1_case(route: Eq01P3Route, carrier: bool, probability: f64) -> Eq01P3G1Outcome {
    let day = EQ01_P3_DAY;
    let (mut shard, program) = eq01_p3_shard(1);
    eq01_p3_set_g1_probability(&mut shard, probability);
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    let record = eq01_p3_infection(&mut shard, &program, 0, bacteria, EQ01_P3_BLOODSTREAM, 0);
    if carrier {
        eq01_p3_carriage(&mut shard, &program, 0, bacteria, record, day);
    }
    shard.seed_infection_context_stocks();
    let (immune, baseline, effect) = match route {
        // The immune event fires and the drug term would also retire the
        // episode: upstream classifies it as an immune clearance.
        Eq01P3Route::Immune => (true, 0.0, 2.0),
        Eq01P3Route::DrugEffectAboveThreshold => (false, 0.0, 2.0),
        // Retires through negative growth while the drug term is 5e-7.
        Eq01P3Route::DrugEffectBelowThreshold => (false, -2.0, 5e-7),
        Eq01P3Route::NoRetirement => (false, 0.0, 0.5),
    };
    shard.immune_clearance = immune;
    let infection = &mut shard.infections[bacteria];
    infection.clearance_base_log_odds[record] = if immune { 1_000.0 } else { -1_000.0 };
    infection.baseline_change[record] = baseline;
    infection.antibiotic_effect[record] = effect;
    infection.response_multiplier[record] = 1.0;
    infection.level[record] = 1.0;
    shard.daily_summary.begin_day(true);
    let report = shard.progress_infections(day, 0x0E01_9361);
    let pair = microbiome_pair(0, bacteria, shard.program.bacteria_count());
    Eq01P3G1Outcome {
        retired: shard.infections[bacteria].len() == 0,
        carriage_present: shard.microbiomes.contains(0, bacteria),
        carriage_flag: shard.acquisition_population.has_microbiome(bacteria, 0),
        clearance_due: pair_clearance_due_for_test(&shard, pair, day),
        clearance_events: shard
            .daily_summary
            .scalar_for_test(DailyScalar::MicrobiomeClearanceEvents),
        off_drug_clearances: shard
            .daily_summary
            .bacteria_counts(DailyBacteriaCount::MicrobiomeClearancesOffDrug)[bacteria],
        report,
    }
}

#[test]
fn eq01_p3_g1_carriage_draw_truth_table_through_progress_infections() {
    // immune / drug effect above 1e-6 / drug effect at or below 1e-6 /
    // no retirement, each with and without same-bacterium carriage, at
    // p = 1 so every taken draw clears.
    for route in [
        Eq01P3Route::Immune,
        Eq01P3Route::DrugEffectAboveThreshold,
        Eq01P3Route::DrugEffectBelowThreshold,
        Eq01P3Route::NoRetirement,
    ] {
        for carrier in [false, true] {
            let outcome = eq01_p3_g1_case(route, carrier, 1.0);
            let retires = route != Eq01P3Route::NoRetirement;
            let drug_assisted = route == Eq01P3Route::DrugEffectAboveThreshold;
            let cleared = drug_assisted && carrier;
            let context = format!("{route:?}, carrier {carrier}");
            assert_eq!(outcome.retired, retires, "{context}: retirement");
            assert_eq!(
                outcome.report.drug_assisted_clearances,
                u64::from(drug_assisted),
                "{context}: drug-assisted classification"
            );
            assert_eq!(
                outcome.report.drug_assisted_carriage_clearance_draws,
                u64::from(cleared),
                "{context}: only a drug-assisted carrier takes the draw"
            );
            assert_eq!(
                outcome.report.drug_assisted_carriage_clearances,
                u64::from(cleared),
                "{context}: p = 1 clears every drawn carriage"
            );
            assert_eq!(
                outcome.carriage_present,
                carrier && !cleared,
                "{context}: carriage presence"
            );
            assert_eq!(outcome.carriage_flag, outcome.carriage_present);
            assert_eq!(
                (outcome.clearance_events, outcome.off_drug_clearances),
                (u64::from(cleared), u64::from(cleared)),
                "{context}: the clearance is recorded like ordinary carriage clearance"
            );
            if carrier && retires && !cleared {
                let due = outcome
                    .clearance_due
                    .expect("an undrawn retirement resumes ordinary carriage scheduling");
                assert!(
                    u64::from(due) > EQ01_P3_DAY,
                    "{context}: resumption is next-day"
                );
            } else {
                assert_eq!(
                    outcome.clearance_due, None,
                    "{context}: no carriage schedule is resumed"
                );
            }
        }
    }
}

#[test]
fn eq01_p3_g1_zero_probability_draws_but_resumes_carriage() {
    let outcome = eq01_p3_g1_case(Eq01P3Route::DrugEffectAboveThreshold, true, 0.0);
    assert!(outcome.retired);
    assert_eq!(outcome.report.drug_assisted_clearances, 1);
    assert_eq!(outcome.report.drug_assisted_carriage_clearance_draws, 1);
    assert_eq!(outcome.report.drug_assisted_carriage_clearances, 0);
    assert!(outcome.carriage_present && outcome.carriage_flag);
    assert_eq!(outcome.clearance_events, 0);
    assert!(
        outcome.clearance_due.is_some(),
        "a failed draw resumes ordinary carriage scheduling"
    );
}

#[test]
fn eq01_p3_g1_draw_is_keyed_by_day_person_and_bacterium() {
    // Default p = 0.8 (upstream src/config.rs:11771). The expected outcome
    // of every carrier re-derives the documented key independently:
    // splitmix64(seed ^ day*0xA24B_AED4_963E_E407
    //   ^ person*0x9FB2_1C65_1E98_DF25 ^ bacterium*0xC13F_A9A9_02A6_328F
    //   ^ 0x588E_6B5D_163A_7FB2) < 0.8 on the 53-bit unit scale.
    let people = 64usize;
    let day = EQ01_P3_DAY;
    let seed = 0x0E01_9362u64;
    let (mut shard, program) = eq01_p3_shard(people);
    assert_eq!(
        shard
            .resistance_program
            .drug_assisted_carriage_clearance_probability()
            .to_bits(),
        0.8f64.to_bits()
    );
    shard.immune_clearance = false;
    let bacteria = route_test_bacteria_idx("escherichia_coli");
    for person in 0..people {
        let record = eq01_p3_infection(
            &mut shard,
            &program,
            person,
            bacteria,
            EQ01_P3_BLOODSTREAM,
            0,
        );
        eq01_p3_carriage(&mut shard, &program, person, bacteria, record, day);
        shard.infections[bacteria].antibiotic_effect[record] = 2.0;
    }
    shard.seed_infection_context_stocks();
    shard.daily_summary.begin_day(true);
    let report = shard.progress_infections(day, seed);
    assert_eq!(report.drug_assisted_clearances, people as u64);
    assert_eq!(report.drug_assisted_carriage_clearance_draws, people as u64);
    let mut expected_cleared = 0u64;
    for person in 0..people {
        let key = seed
            ^ day.wrapping_mul(0xA24B_AED4_963E_E407)
            ^ ((shard.global_start + person) as u64).wrapping_mul(0x9FB2_1C65_1E98_DF25)
            ^ (bacteria as u64).wrapping_mul(0xC13F_A9A9_02A6_328F)
            ^ 0x588E_6B5D_163A_7FB2;
        let unit = ((splitmix64(key) >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
        let cleared = unit < 0.8;
        expected_cleared += u64::from(cleared);
        assert_eq!(
            shard.microbiomes.contains(person, bacteria),
            !cleared,
            "person {person}: keyed draw {unit}"
        );
    }
    assert_eq!(report.drug_assisted_carriage_clearances, expected_cleared);
    assert!(
        expected_cleared > 0 && expected_cleared < people as u64,
        "the fixture must exercise both draw outcomes"
    );
    assert_eq!(
        shard
            .daily_summary
            .scalar_for_test(DailyScalar::MicrobiomeClearanceEvents),
        expected_cleared
    );
}

#[test]
fn drug_assisted_carriage_clearance_salt_is_distinct_from_every_shared_base_key() {
    // Every v3 draw is counter-keyed, so the new draw cannot shift another
    // stream. It also must not coincide with another key on the same
    // `seed ^ day*A ^ person*B` base: for any bacteria pair the remaining
    // terms must differ from the carriage-resumption schedule, sepsis
    // recovery, infection transition/promotion/reversion, raw-base and
    // travel-destination keys, and the sepsis-mortality draw without a
    // bacterium term.
    const C: u64 = 0xC13F_A9A9_02A6_328F;
    let bacteria_count = BACTERIA_LIST.len() as u64;
    let mut shared_tails = vec![0x91E1_0DA5_C79E_7B1Du64, 0x1F83_D9AB_FB41_BD6B, 0];
    for mechanism in 0..64u64 {
        shared_tails.push(0x4528_21E6_38D0_1377 ^ mechanism);
        shared_tails.push(0xBE54_66CF_34E9_0C6C ^ mechanism);
        shared_tails.push(0xC0AC_29B7_C97C_50DD ^ mechanism);
    }
    for bacteria in 0..bacteria_count {
        let g1_tail = bacteria.wrapping_mul(C) ^ DRUG_ASSISTED_CARRIAGE_CLEARANCE_DRAW_DOMAIN;
        for other in 0..bacteria_count {
            for &tail in &shared_tails {
                assert_ne!(g1_tail, other.wrapping_mul(C) ^ tail);
            }
        }
        // Travel destination (`^ C`, no bacterium term) and the
        // bacterium-free sepsis-mortality draw on the same base.
        assert_ne!(g1_tail, C);
        assert_ne!(g1_tail, 0xB547_0917_9216_D5D9);
    }
}

#[test]
fn eq01_p3_g2_bonus_feeds_the_g1_drug_assisted_classification() {
    // The drug-assisted flag uses the same effect as the level step, so it
    // includes the MDR-TB bonus (MDR-TB has a carriage compartment). The
    // response multiplier is chosen so only explicit-plus-bonus clears.
    let tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let linezolid = eq01_p3_drug("linezolid");
    let amikacin = eq01_p3_drug("amikacin");
    let explicit =
        eq01_p3_explicit_activity(tb, usize::from(EQ01_P3_BLOODSTREAM), &[linezolid, amikacin]);
    let bonus = eq01_p3_effect_with_bonus(explicit, 1.0) - explicit;
    let response = 1.0 / (explicit + 0.5 * bonus);
    assert!(explicit * response < 1.0 && (explicit + bonus) * response > 1.0);
    for minimum_qualifying_drugs in [2usize, 63] {
        let (mut shard, program) = eq01_p3_shard(1);
        eq01_p3_set_g1_probability(&mut shard, 1.0);
        let mut resistance = (*shard.resistance_program).clone();
        resistance.set_mdr_tb_minimum_qualifying_drugs_for_test(minimum_qualifying_drugs);
        shard.resistance_program = Arc::new(resistance);
        shard.immune_clearance = false;
        let record = eq01_p3_infection(&mut shard, &program, 0, tb, EQ01_P3_BLOODSTREAM, 0);
        eq01_p3_carriage(&mut shard, &program, 0, tb, record, EQ01_P3_DAY);
        shard.infections[tb].response_multiplier[record] = response;
        eq01_p3_start_drugs(&mut shard, 0, &[linezolid, amikacin]);
        shard.treatments.rebuild_activity_snapshot();
        shard.seed_infection_context_stocks();
        let (_, _, _, _, applications) = shard.apply_activity(EQ01_P3_DAY, 0x0E01_93A5);
        let report = shard.progress_infections(EQ01_P3_DAY, 0x0E01_93A6);
        let bonus_applies = minimum_qualifying_drugs == 2;
        assert_eq!(applications, u64::from(bonus_applies));
        assert_eq!(report.drug_assisted_clearances, u64::from(bonus_applies));
        assert_eq!(
            report.drug_assisted_carriage_clearances,
            u64::from(bonus_applies)
        );
        assert_eq!(shard.infections[tb].len(), usize::from(!bonus_applies));
        assert_eq!(shard.microbiomes.contains(0, tb), !bonus_applies);
    }
}

#[test]
fn eq01_p3_worker_run_loop_applies_g2_and_g1_in_production_order() {
    // Deterministic production-order fixture (the F20 fallback when a
    // natural run gives no nonzero telemetry): one pass of the real worker
    // `run` loop, whose daily order is treatment cessation, decay/refill and
    // initiation, mortality, snapshot rebuild, carriage progression,
    // `apply_activity`, then `progress_infections`. Courses start the
    // previous day, so they are exempt from today's cessation draw and are
    // refilled to their configured initial levels.
    let day = EQ01_P3_DAY;
    let (mut shard, program) = eq01_p3_shard(2);
    // The worker loop's HGT phase requires the production donor index;
    // every fixture mask is empty, so the fresh index is already exact.
    enable_production_donor_index(&mut shard, 2, &program);
    eq01_p3_set_g1_probability(&mut shard, 1.0);
    shard.immune_clearance = false;
    let tb = route_test_bacteria_idx("mdr_mycobacterium_tuberculosis");
    let escherichia_coli = route_test_bacteria_idx("escherichia_coli");
    let linezolid = eq01_p3_drug("linezolid");
    let amikacin = eq01_p3_drug("amikacin");
    let meropenem = eq01_p3_drug("meropenem");
    // Person 0: MDR-TB on two qualifying drugs, slow response so the
    // record survives the day and its level shows the bonus.
    let tb_record = eq01_p3_infection(&mut shard, &program, 0, tb, EQ01_P3_BLOODSTREAM, 0);
    let response = 0.001;
    shard.infections[tb].response_multiplier[tb_record] = response;
    // Person 1: an E. coli carrier whose small infection one potent
    // course retires today through drug activity.
    let ecoli_record = eq01_p3_infection(
        &mut shard,
        &program,
        1,
        escherichia_coli,
        EQ01_P3_BLOODSTREAM,
        0,
    );
    shard.infections[escherichia_coli].level[ecoli_record] = 0.002;
    eq01_p3_carriage(&mut shard, &program, 1, escherichia_coli, ecoli_record, day);
    eq01_p3_start_drugs_on(&mut shard, 0, &[linezolid, amikacin], (day - 1) as u32);
    eq01_p3_start_drugs_on(&mut shard, 1, &[meropenem], (day - 1) as u32);
    shard.treatments.rebuild_activity_snapshot();
    shard.seed_infection_context_stocks();

    let report = shard.run(GenotypeEpochRunConfig {
        passes: 1,
        epoch_start: day,
        seed: 0x0E01_93B1,
        calibration_collect_stride: 0,
        clearance_prefetch_distance: 0,
    });
    assert_eq!(report.completed_passes, 1);
    assert_eq!(report.mdr_tb_multidrug_bonus_applications, 1);
    assert_eq!(report.drug_assisted_infection_clearances, 1);
    assert_eq!(report.drug_assisted_carriage_clearance_draws, 1);
    assert_eq!(report.drug_assisted_carriage_clearances, 1);
    assert_eq!(
        report.microbiome_clearance_events, 1,
        "the G1 clearance is a run-level microbiome clearance event"
    );
    assert!(!shard.microbiomes.contains(1, escherichia_coli));
    assert!(!shard
        .acquisition_population
        .has_microbiome(escherichia_coli, 1));
    assert_eq!(shard.infections[escherichia_coli].len(), 0);
    assert_eq!(shard.infections[tb].len(), 1);
    let explicit =
        eq01_p3_explicit_activity(tb, usize::from(EQ01_P3_BLOODSTREAM), &[linezolid, amikacin]);
    let expected_level = (1.0 + 0.0 - eq01_p3_effect_with_bonus(explicit, 1.0) * response * 1.0)
        .max(0.0)
        .min(program.bacteria_max_level()[tb]);
    assert_eq!(
        shard.infections[tb].level[tb_record].to_bits(),
        expected_level.to_bits(),
        "the production loop scales explicit activity plus both bonus terms"
    );
}

/// EQ-01 P3 bounded effect witness (F20 pattern): one fixed-input run
/// through the exact production construction and run configuration that
/// `v3_full_horizon --output-mode full` uses, reporting the G1/G2
/// telemetry and the Full-output digest so it can be bound to a binary run
/// of the same scenario (`AMR_EQ01_P3_WITNESS_EXPECTED_OUTPUT_SHA256`).
#[test]
#[ignore = "Expensive full-run parameter comparison. Run explicitly in the release suite."]
fn eq01_p3_production_run_effect_witness() {
    let parameter = |name: &str, default: u64| -> u64 {
        std::env::var(name)
            .map(|value| {
                value
                    .parse::<u64>()
                    .unwrap_or_else(|error| panic!("invalid {name}={value:?}: {error}"))
            })
            .unwrap_or(default)
    };
    let people = parameter("AMR_EQ01_P3_WITNESS_POPULATION", 20_000) as usize;
    let passes = parameter("AMR_EQ01_P3_WITNESS_PASSES", 730) as usize;
    let epoch_start = parameter("AMR_EQ01_P3_WITNESS_EPOCH_START", 25_550);
    let seed = parameter("AMR_EQ01_P3_WITNESS_SEED", 0xE0193);
    let workers = parameter("AMR_EQ01_P3_WITNESS_WORKERS", 8) as usize;
    let run_id = 42u32;
    let mut runtime = GenotypeEpochRuntime::new_with_matched_baseline_full_output(
        matched_baseline_runtime_config(people, workers, seed),
        crate::config::matched_baseline_inputs(),
    );
    let report = runtime.run(GenotypeEpochRunConfig {
        passes,
        epoch_start,
        seed,
        calibration_collect_stride: 1,
        clearance_prefetch_distance: 128,
    });
    drop(runtime);
    let artifact = crate::engine_v3::full_output::V3FullOutputArtifact::new(
        crate::engine_v3::full_output::V3FullOutputIdentity::baseline(run_id).unwrap(),
        (&report).into(),
    )
    .unwrap();
    let mut csv = Vec::new();
    let attestation = artifact.write_fixture_csv(&mut csv).unwrap();
    eprintln!(
        "AMR_EQ01_P3_WITNESS\tpeople={people}\tpasses={passes}\tepoch_start={epoch_start}\tseed={seed}\tworkers={workers}\trun_id={run_id}\trows={}\toutput_sha256={}\tmodel_checksum={}\tmdr_tb_multidrug_bonus_applications={}\tdrug_assisted_infection_clearances={}\tdrug_assisted_carriage_clearance_draws={}\tdrug_assisted_carriage_clearances={}\tmicrobiome_clearance_events={}\tclearance_candidates={}\timmune_clearance_events={}",
        attestation.rows,
        attestation.sha256,
        report.checksum,
        report.mdr_tb_multidrug_bonus_applications,
        report.drug_assisted_infection_clearances,
        report.drug_assisted_carriage_clearance_draws,
        report.drug_assisted_carriage_clearances,
        report.microbiome_clearance_events,
        report.clearance_candidates,
        report.immune_clearance_events,
    );
    if let Ok(expected) = std::env::var("AMR_EQ01_P3_WITNESS_EXPECTED_OUTPUT_SHA256") {
        assert_eq!(
            attestation.sha256, expected,
            "the witness must reproduce the binary run's Full output"
        );
    }
    assert!(
        report.drug_assisted_carriage_clearances <= report.drug_assisted_carriage_clearance_draws
    );
    assert!(
        report.drug_assisted_carriage_clearance_draws <= report.drug_assisted_infection_clearances
    );
    assert!(
        report.drug_assisted_infection_clearances
            <= report.clearance_candidates - report.immune_clearance_events
    );
    assert!(report.drug_assisted_carriage_clearances <= report.microbiome_clearance_events);
    assert!(
        report.drug_assisted_carriage_clearances > 0,
        "G1 must fire naturally in the bounded witness scenario"
    );
}
